#!env python
from __future__ import annotations
import logging
from .elements import periodic_table
import os
import pathlib
import re
from collections import UserDict, OrderedDict
from copy import deepcopy
import json
from dataclasses import dataclass

import jsonschema

with open((pathlib.Path(__file__).parent / 'molpro_input.json').as_posix(), 'r') as f:
    schema = json.load(f)

# jsonschema.validate(instance, schema) re-resolves the schema's whole $ref/$dynamicRef graph from
# scratch on every call (tens of milliseconds for this schema), even though that graph never
# changes. Building the validator once and reusing it for every validate() call, here and
# throughout this module, cuts each call to well under a millisecond.
_validator = jsonschema.validators.validator_for(schema)(schema)

_logger = logging.getLogger(__name__)
_symmetry_commands = {
    '': '',
    'automatic': 'symmetry,auto',
    'none': 'symmetry,nosym'
}
assert (set(_symmetry_commands.keys()).issubset(set(schema['properties']['symmetry']['enum'])))


def symmetry_commands():
    return _symmetry_commands


#: The number of irreducible representations of the Abelian point groups, the subgroups of D2h, that Molpro works in
_abelian_group_irreps = {'c1': 1, 'ci': 2, 'cs': 2, 'c2': 2, 'c2v': 4, 'c2h': 4, 'd2': 4, 'd2h': 8}


def number_of_symmetries(point_group: str) -> int | None:
    r"""
    The number of irreducible representations, and so of orbital symmetries, of the point group that Molpro
    uses, as reported in its output.

    :param point_group: The name of the point group, eg C2v. Case is ignored.
    :return: The number of irreducible representations, or None if the point group is not recognised.
    """
    return _abelian_group_irreps.get(str(point_group).strip().lower())


_symmetry_command_aliases = {
    'nosym': 'symmetry,nosym',
}

_hamiltonians = {
    'AE': {'text': 'All Electron', 'basis_string': ''},
    'PP': {'text': 'Pseudopotential', 'basis_string': '-PP'},
    'DK': {'text': 'Douglas-Kroll-Hess', 'basis_string': '-DK'},
    'DK3': {'text': 'Douglas-Kroll-Hess 3', 'basis_string': '-DK3'},
    'X2C': {'text': 'Exact two-component (X2C)', 'basis_string': '-X2C'},
}
assert (set(_hamiltonians.keys()).issubset(set(schema['properties']['hamiltonian']['enum'])))


def _dkho_to_hamiltonian(dkho) -> str:
    """Convert a Molpro DKHO value to a hamiltonian name; 101 selects X2C"""
    dkho = str(dkho).strip()
    if dkho == '101':
        return 'X2C'
    return 'DK' if dkho in ('1', '2') else 'DK' + dkho


def hamiltonians() -> dict[str, dict[str, str]]:
    """ Returns a dictionary containing the supported hamiltonians."""
    return _hamiltonians


_local_orbital_types = {
    'ibo': {'text': 'Intrinsic Bond', 'command': 'ibba'},
    'pipek': {'text': 'Pipek-Mezey', 'command': 'locali,pipek'},
    'nbo': {'text': 'NBO', 'command': 'nbo'},
    'boys': {'text': 'Boys', 'command': 'locali'},
}


def local_orbital_types()->dict[str,dict[str,str]]:
    r"""
    Return a dictionary containing the supported local orbital types.
    """
    return _local_orbital_types


_parameter_commands = {
    'parameter': 'gparam',
    'threshold': 'gthresh',
    'print': 'gprint',
}

_job_types = {
    'SP': 'Single geometry',
    'OPT': 'Geometry optimization',
    'FREQ': 'Hessian',
    'OPT+FREQ': 'Geometry and hessian',
    'INTERACT': 'Non-covalent complex',
}
assert (set(_job_types.keys()).issubset(set([a['const'] for a in schema['properties']['job_type']['anyOf']])))


def job_types() -> dict:
    r"""
    Return the supported job types.
    """
    return _job_types


_job_type_aliases = {
    '{optg}': 'optg',
    '{freq}': 'frequencies',
    'freq': 'frequencies',
}
_orientation_options = {
    'mass': 'mass',
    'charge': 'charge',
    'none': 'noorient'
}
assert (set(_orientation_options.keys()).issubset(set(schema['properties']['orientation']['enum'])))


def orientation_options():
    return _orientation_options


properties = {
    'Dipole moment': 'gexpec,dm',
    'Quadrupole moment': 'gexpec,qm',
    'Second moment': 'gexpec,sm',
    'Kinetic energy': 'gexpec,ekin',
    'Cowan-Griffin': 'gexpec,rel',
    'Mass-velocity': 'gexpec,massv',
    'Darwin': 'gexpec,darw',
}

_initial_orbital_methods = ['HF', 'KS']

_supported_methods = None
_procedures_registry = None


def supported_methods():
    r"""
    Returns a list of supported methods.
    """
    from pymolpro.registry import procedures_registry
    global _supported_methods
    if _supported_methods is not None: return _supported_methods

    _procedures_registry = procedures_registry()
    _supported_methods = []
    for keyfound in _procedures_registry.keys():
        if _procedures_registry[keyfound]['class'] == 'PROG':
            _supported_methods.append(_procedures_registry[keyfound]['name'])

    return _supported_methods


def procedures_registry()->dict:
    r"""
    Returns a dictionary with procedure names as keys and procedures as values.
    """
    global _procedures_registry
    if _procedures_registry is not None: return _procedures_registry
    try:
        _procedures_registry = procedures_registry()
        if not _procedures_registry:
            raise ValueError
    except Exception as e:
        _procedures_registry = {}
    return _procedures_registry


@dataclass
class JobStep:
    command: str
    options: list
    directives: list

    def __init__(self, card: str):
        self.load(card)

    def load(self, card: str):
        lines = card.replace(';', '\n').split('\n')
        fields = lines[0].split(',')
        self.command = fields[0]
        # self.options = OrderedDict()
        self.options = fields[1:]
        self.directives = lines[1:]

    def dump(self, braces=True):
        card = ('{' if braces else '') + self.command
        for option in self.options:
            card += ',' + option
        for directive in self.directives:
            card += '\n' + directive
        if braces:
            card += '}'
        return card


_default_job_type_commands = {k: v['default'] for k, v in schema['properties']['job_type_commands']['items'].items()}


_multiconfigurational_commands = ['multi', 'casscf', 'mcscf']


def _multiconfigurational_command(step: str) -> bool:
    """Whether a method step is an MCSCF calculation."""
    return re.split(r'[,;\n]', step.strip().lstrip('{'))[0].strip().lower() in _multiconfigurational_commands


#: Multireference methods, which follow an MCSCF calculation, with a separate step for each state
_multireference_methods = ['mrci', 'nevpt2', 'caspt2']


def _multireference_command(step: str, generated: bool = False) -> bool:
    """Whether a method step is a multireference (mrci, nevpt2, caspt2) step that is to be repeated for each state.
    That is so if it has no wf directive, or if generated is true and its only directives are wf and state, which
    are those that are generated from the 'states' field."""
    js = JobStep(step.strip().lstrip('{').rstrip('}'))
    if re.sub('^(df-|pno-)', '', js.command.strip().lower()) not in _multireference_methods:
        return False
    if generated:
        return all(re.match(' *(wf|state) *,', d, re.IGNORECASE) for d in js.directives)
    return not any(re.match(' *wf *,', d, re.IGNORECASE) for d in js.directives)


#: Methods that need orbitals from a preceding Hartree-Fock step, which is written for them if it is not specified
_reference_dependent_methods = ['ccsd', 'ccsd(t)', 'mp2', 'mp3', 'mp4', 'cisd', 'qcisd', 'qcisd(t)', 'bccd', 'bccd(t)',
                                'cc2', 'eom-ccsd', 'mrci', 'nevpt2', 'caspt2']


def _reference_dependent_command(step: str) -> bool:
    """Whether a method step is one that needs a preceding Hartree-Fock step"""
    js = JobStep(step.strip().lstrip('{').rstrip('}'))
    return re.sub('^(df-|pno-|ldf-)', '', js.command.strip().lower()) in _reference_dependent_methods


_eom_ccsd_method = 'eom-ccsd'

#: The orbital spaces that can be defined in the 'spaces' field
_space_keys = ['frozen', 'core', 'closed', 'occ', 'mcclosed', 'mcocc']

#: Response methods that are not in the Molpro registry, but which the reader recognises as method steps, so that
#: the states specified in them can be read into the 'states' field. They are not offered as supported_methods().
_response_methods = ['tddft', 'cc2', _eom_ccsd_method]


def _cc2_command(step: str) -> bool:
    """Whether a method step is cc2 or df-cc2, which compute excited states if states are specified."""
    return re.split(r'[,;\n]', step.strip().lstrip('{'))[0].strip().lower() in ['cc2', 'df-cc2']


def _cpmcscf_command(step: str) -> bool:
    """Whether a method step is a cpmcscf gradient step."""
    return re.split(r'[,;\n]', step.strip().lstrip('{'))[0].strip().lower() == 'cpmcscf'


def _without_cpmcscf(step: str) -> str:
    """A method step without any cpmcscf directive, which is generated from the 'states' field."""
    if not _multiconfigurational_command(step):
        return step
    lines = step.strip().lstrip('{').rstrip('}').replace(';', '\n').split('\n')
    return '\n'.join(line for line in lines if not re.match(r' *cpmcscf *,', line, re.IGNORECASE))


def _eom_ccsd_command(step: str) -> bool:
    """Whether a method step is the pseudo-method eom-ccsd, which is written as a ccsd step with an eom directive."""
    return re.split(r'[,;\n]', step.strip().lstrip('{'))[0].strip().lower() == _eom_ccsd_method


def _split_bracket_protected_string(string: str) -> list[str]:
    """Split at commas that are not inside square brackets."""
    fields, depth, current = [], 0, ''
    for c in string:
        depth += (c == '[') - (c == ']')
        if c == ',' and depth == 0:
            fields.append(current)
            current = ''
        else:
            current += c
    return fields + [current]


def _tddft_command(step: str) -> bool:
    """Whether a method step is a tddft step."""
    return re.split(r'[,;\n]', step.strip().lstrip('{'))[0].strip().lower() == 'tddft'


def _kohn_sham_command(step: str) -> bool:
    """Whether a method step is a ks, rks or uks step, possibly with a density-fitting prefix."""
    return re.sub(r'^(df-|ldf-|pno-)', '', JobStep(step).command.strip().lower()) in ['ks', 'rks', 'uks']


def _symmetry_product(a: int, b: int) -> int:
    """The irreducible representation number of the direct product of irreps a and b, for an Abelian group."""
    return ((a - 1) ^ (b - 1)) + 1


_orbital_commands = ['hf', 'rhf', 'uhf', 'ks', 'rks', 'uks', 'avas']


def _expand_tddft(steps: list[str]) -> list[str]:
    r"""
    Expand the pseudo-methods tddft and utddft into the Kohn-Sham step that computes the reference, followed by tddft:
    'tddft,pw91' gives 'ks,pw91', 'tddft', and 'utddft,pw91' gives 'uks,pw91', 'tddft'.
    The functional is the first option that is not of the form key=value; any other options stay with the tddft step.
    Without a functional, 'ks' or 'uks' is still written, with none specified, unless an orbital method (hf, ks, ...)
    has already appeared in steps, in which case a plain tddft step uses it. A utddft step always has its own uks.
    Any other step is returned unchanged.
    """
    result = []
    for step in steps:
        js = JobStep(step)
        command = js.command.strip().lower()
        if command not in ['tddft', 'utddft']:
            result.append(step)
            continue
        options = list(js.options)
        functional = None
        for index, option in enumerate(options):
            if option.strip() and not re.search(r'[=\[]', option) and not option.strip()[0].isdigit():
                functional = options.pop(index).strip()
                break
        has_orbitals = any(re.sub(r'^(df-|ldf-|pno-)', '', JobStep(s).command.strip().lower()) in _orbital_commands
                           for s in result)
        if functional is None and command == 'tddft' and has_orbitals:
            result.append(step)
            continue
        reference = JobStep('uks' if command == 'utddft' else 'ks')
        if functional is not None:
            reference.options = [functional]
        js.command = 'tddft'
        js.options = options
        result += [reference.dump(braces=False), js.dump(braces=False)]
    return result


def _split_quote_protected_string(string, delimiter):
    result = ['']
    quoted = False
    for s in string:
        if not quoted and s == delimiter:
            result.append('')
        else:
            if quoted and s in '\'"':
                quoted = False
            elif not quoted and s in '\'"':
                quoted = True
            result[-1] = result[-1] + s
    return result


def _load_permissive_json(string):
    if type(string) != str:
        return string
    string_with_quoted_parts_removed = re.sub(r"'[^']*'", '', re.sub(r'"[^"]*"', '', string))
    if ';' in string_with_quoted_parts_removed or '\n' in string_with_quoted_parts_removed:
        return string
    _string = string.strip()
    if _string[0] == '{' and string[-1] == '}': _string = _string[1:-1]
    try:
        result = json.loads('{' + _string + '}')
        _validator.validate(result)
    except json.decoder.JSONDecodeError:
        result = json.loads(_convert_keyval_to_json(_string))
        _validator.validate(result)
    return result


def _convert_keyval_to_json(string):
    split = {}
    result = ''
    for keyval in _split_quote_protected_string(string, ','):
        key, value = re.split(r'[=:]', keyval, maxsplit=1)
        key = re.sub(r'["\']', '', key).strip()
        value = re.sub(r'["\']', '', value).strip()
        if key == 'basis' and 'default' not in value:
            value = 'default=' + value
        if key == 'basis':
            value_split = value.split(',')
            value = '{'
            for index, field in enumerate(value_split):
                field_split = field.split('=')
                if index == 1:
                    value = value + '"elements":{'
                value = value + '"' + field_split[0] + '":"' + (field_split[1] if len(field_split) > 1 else '') + '",'
                if index == len(value_split) - 1 and index != 0:
                    value = value[:-1] + '},'
            value = value[:-1] + '}'
        elif value == 'True':
            value = True
        elif value == 'False':
            value = False
        else:
            value = '"' + value + '"'
        result += (',' if result else '{') + '"' + key + '":' + value
    return result + '}'


class InputSpecification(UserDict):
    """ A declarative specification of a Molpro input. Almost any simple input - no loops or logic - that requests a single quantum-mechanical method, possibly with geometry optimisation using a different method, can be represented. The class can be instantiated from a procedural Molpro input, or from a JSON string or dictionary.    If both an input and a specification are provided, the specification is ignored.

    The class is a dictionary with some extra methods, with all the data contained in the dictionary, which is constrained to conform with the molpro_input JSON schema, https://www.molpro.net/schema/molpro_input.json ."""

    _hartree_fock_methods = ['RHF', 'RKS', 'UHF', 'UKS', 'LDF-RHF', 'LDF-UHF']

    @classmethod
    def default_instance(cls) -> 'InputSpecification':
        """Factory method for creating a default instance generated from the schema."""
        self = cls()
        for k, v in schema['properties'].items():
            if 'default' in v:
                self[k] = v['default']
            elif k == 'basis':
                self[k] = {'default': v['properties']['default']['default']}
            elif k == 'job_type_commands':
                self[k] = {k2: v2['default'] for k2, v2 in v['items'].items()}
        self.validate()
        return self

    @property
    def with_defaults(self) -> InputSpecification:
        """A copy of this specification with all defaults filled in from the schema."""
        result = self.default_instance()
        for k, v in self.items():
            if k in result and type(result[k]) is str and type(v) is list and len(v) == 1:
                result[k] = v[0]
            elif k in result and type(result[k]) is dict and type(v) is dict:
                for k2, v2 in v.items():
                    result[k][k2] = v2
            else:
                result[k] = v
        if 'spin' not in self:
            result['spin'] = (self.open_shell_electrons) % 2 - 2
        for key in ['method', 'basis']:
            if 'geometry_' + key not in result and key in result:
                result['geometry_' + key] = result[key]
        return result

    @property
    def without_defaults(self) -> InputSpecification:
        """A copy of this specification with any values equal to the schema default removed."""
        result = type(self)()
        di = self.default_instance()
        for k, v in self.items():
            if k in di and type(di[k]) is str and type(v) is list and len(v) == 1:
                if v[0] != di[k]:
                    result[k] = v[0]
            else:
                if k not in di or v != di[k]:
                    result[k] = v
        return result

    def _ensure_orbital_method(self):
        """
        Ensure that the 'method' field starts with a valid orbital method.
        If not present, set to default. If invalid, prepend 'rhf' or 'uhf'.
        """
        if 'method' not in self or not self['method']:
            self['method'] = self.with_defaults['method']
            return
        methods = self['method'].split(';') if isinstance(self['method'], str) else self['method']
        if not methods:
            self['method'] = self.with_defaults['method']
            return
        methods = _expand_tddft(methods)
        if methods != self['method']:
            self['method'] = methods
        if methods[0].lower().split(',')[0] not in ['hf', 'rhf', 'uhf', 'ks', 'rks', 'uks', 'avas']:
            self['method'] = ['hf' if methods[0].lower()[0] != 'u' else 'uhf'] + methods

    def _method_steps(self) -> list[str]:
        r"""
        The method steps as they are written in the input, which includes the steps that are implied by the
        'method' field: the Hartree-Fock reference before a method that needs one, and the mcscf step before a
        multireference method.
        """
        methods = self.with_defaults.get('method', [])
        steps = [methods] if isinstance(methods, str) else list(methods)
        if steps and _reference_dependent_command(steps[0]):
            steps = ['rhf'] + steps
        generated = bool(self.get('states'))
        if not any(_multiconfigurational_command(step) for step in steps):
            for index, step in enumerate(steps):
                if _multireference_command(step, generated):
                    steps.insert(index, 'mcscf')
                    break
        return steps

    @staticmethod
    def _without_implied_steps(steps: list[str]) -> list[str]:
        r"""The inverse of _method_steps: remove the bare steps that are implied by the step that follows."""
        steps = list(steps)
        for index in range(len(steps) - 2, -1, -1):
            if steps[index].strip().lower() == 'mcscf' and _multireference_command(steps[index + 1]):
                del steps[index]
        if len(steps) > 1 and steps[0].strip().lower() == 'rhf' and _reference_dependent_command(steps[1]):
            del steps[0]
        return steps

    @property
    def job_steps(self) -> list[JobStep]:
        r"""
        Returns the job steps in this input, including the method steps that are implied by the method, such as the
        Hartree-Fock reference of a coupled-cluster method.
        """
        job_steps = []
        defaulted = self.with_defaults
        if 'method' in defaulted:
            for method_step in self._method_steps():
                job_steps.append(JobStep(method_step))
        for step in defaulted['job_type_commands'][defaulted['job_type']]:
            job_steps.append(JobStep(step))
        return job_steps

    def set_job_step(self, job_step: JobStep, index: int):
        r"""
        Replace one of the job steps, as numbered by :py:attr:`job_steps`.

        The steps are the method steps first, including those implied by the method, followed by the commands
        belonging to the job type. A step that is implied stops being so once it has options or directives.

        :param job_step: The new step.
        :param index: The position of the step to replace, in the sequence given by :py:attr:`job_steps`.
        """
        defaulted = self.with_defaults
        methods = self._method_steps()
        if index < 0 or index >= len(self.job_steps):
            raise IndexError('job step index ' + str(index) + ' out of range')
        if index < len(methods):
            methods[index] = job_step.dump(braces=False)
            self['method'] = self._without_implied_steps(methods)
        else:
            job_type = defaulted['job_type']
            commands = list(defaulted['job_type_commands'][job_type])
            commands[index - len(methods)] = job_step.dump(braces=False)
            if not isinstance(self.get('job_type_commands'), dict):
                self['job_type_commands'] = {}
            self['job_type_commands'][job_type] = commands

    def __init__(self, input: str = None, allowed_methods=None, debug: bool = False,
                 specification: dict = None, directory: str = None):
        """

        :param input: Either a text string or a file name containing Molpro procedural input.
        :param allowed_methods: A list of allowed methods to be appended to the defaults.
        :param specification: Initial data to be included in the specification.
        :param directory: The directory where any auxiliary files are located. If not specified, the current working directory will be used.
        """
        super(InputSpecification, self).__init__()
        if allowed_methods is None:
            allowed_methods = []
        self.allowed_methods = list(set(allowed_methods).union(set(supported_methods())).union(_response_methods))
        self.directory = directory
        self.procname = 'ansatz'
        # print('self.allowed_methods',self.allowed_methods)
        # print(specification, type(specification))
        if specification is not None:
            if type(specification) is str:
                _specification = _load_permissive_json(specification)
            else:
                _specification = specification
            # print('Specification:', _specification)
            for k in _specification:
                self[k] = deepcopy(_specification[k])
            if 'method' in self and self['method'] is not None and type(self['method']) is str and self['method'][:3].lower() == 'df-':
                self['method'] = self['method'][3:]
                self['density_fitting'] = True
            self._ensure_orbital_method()
            # print('InputSpecification() input=',input,'specification=',specification, '_specification=',_specification)
        if input is not None:
            # self.parse(input, debug=debug)
            try:
                self.parse(input, debug=debug)
            except Exception as e:
                print('Warning: InputSpecification.parse() has thrown an exception', e,
                      '\nIf unexpected, please report, with a copy of the input, at https://github.com/molpro/iMolpro/issues/new')
                self.clear()
        if False and self.data:
            for field in ['hamiltonian']:
                if field not in self:
                    self[field] = self.with_defaults[field]

    def validate(self):
        """ Validate the specification according to the schema."""
        _validator.validate(json.loads(json.dumps(dict(self))))

    @property
    def ansatz(self) -> str:
        """A string of the form method/basis, or method/basis//geometry_method/geometry_basis summarising the ansatz where possible, otherwise an empty string."""
        _method = self.with_defaults['method']
        _basis = self.with_defaults['basis']['default']
        if 'elements' in self.with_defaults['basis']:
            return ''
        if type(_method) is list:
            _method = _method[-1]
        # if _method[:3].lower() == 'df-':
        #     _method = _method[3:]
        if _method[:3].lower() != 'df-' and self.with_defaults['density_fitting']:
            _method = 'DF-' + _method
        _method = re.sub('[ru]?ks,', '', _method, flags=re.IGNORECASE)
        result = _method.upper() + '/' + _basis
        _geometry_method = self['geometry_method'] if 'geometry_method' in self else self.with_defaults['method']
        _geometry_basis = self['geometry_basis'] if 'geometry_basis' in self else self.with_defaults['basis']
        if self.with_defaults['job_type'][
            :3] == 'OPT':  # and (_geometry_method != self.with_defaults['method'] or _geometry_basis != self.with_defaults['basis']):
            if 'elements' in _geometry_basis:
                return ''
            _geometry_basis = _geometry_basis['default']
            if type(_geometry_method) is list:
                _geometry_method = _geometry_method[-1]
            if _geometry_method[:3].lower() == 'df-':
                _geometry_method = _geometry_method[3:]
            _geometry_method = re.sub('[ru]?ks,', '', _geometry_method, flags=re.IGNORECASE)
            result += '//' + _geometry_method.upper() + '/' + _geometry_basis
        return result

    def parse(self, input: str, debug=False) -> 'InputSpecification':
        r"""
        Take a procedural molpro input, and logically parse it. If it is impossible to do so, an empty specification is returned.

        :param input: Either text that is the input, or a file name containing it.
        """
        if (os.path.isfile(input) and os.access(input, os.R_OK)):
            with open(input, 'r') as f:
                return self.parse(f.read())

        if debug:
            print('InputSpecification.parse() input=', input)

        # print('allowed_methods', self.allowed_methods)
        precursor_methods = ['LOCALI', 'CASSCF', 'OCC', 'CORE', 'CLOSED', 'FROZEN', 'WF',
                             'LOCAL', 'DFIT',
                             'DIRECT', 'EXPLICIT', 'THRESH', 'GTHRESH', 'PRINT', 'GRID']
        df_prefixes = ['', 'DF-']
        postscripts = ['PUT', 'TABLE', 'NOORBITALS', 'NOBASIS']  # FIXME not very satisfactory

        self.clear()
        variables = {}
        geometry_active = False
        self.procname = 'ansatz'
        canonicalised_input_ = re.sub('basis\n(.*)\n *end', r'basis={\1}', input,
                                      flags=re.MULTILINE | re.IGNORECASE | re.DOTALL)
        canonicalised_input_ = re.sub('basis={\n', r'basis={', canonicalised_input_,
                                      flags=re.MULTILINE | re.IGNORECASE | re.DOTALL)
        old_input_ = ''
        count = 100
        while (canonicalised_input_ != old_input_ and count):
            count -= 1
            old_input_ = canonicalised_input_
            canonicalised_input_ = re.sub('basis={([^}]+[^,}])\n([^}]+=[^}]+)}', r'basis={\1,\2}', canonicalised_input_,
                                          flags=re.DOTALL | re.IGNORECASE)
        if not re.match('.*basis={ *s[pdfghi]* *[,}].*', canonicalised_input_, flags=re.DOTALL | re.IGNORECASE):
            canonicalised_input_ = re.sub('basis={ *([^}]*)\n*}', r'basis, \1', canonicalised_input_,
                                          flags=re.DOTALL | re.IGNORECASE)
        canonicalised_input_ = canonicalised_input_.replace('{FREQ}', '{frequencies\nthermo}')  # hack for gmolpro

        if debug:
            print('canonicalised_input_=', canonicalised_input_)

        # parse and protect {....}
        line_end_protected_ = '±'
        for i in range(len(canonicalised_input_)):
            if canonicalised_input_[i] == '{':
                for j in range(i + 1, len(canonicalised_input_)):
                    if canonicalised_input_[j] == '}':
                        canonicalised_input_ = canonicalised_input_[:j] + '}\n' + canonicalised_input_[j + 1:];
                        break
                    elif canonicalised_input_[j] in ';\n':
                        canonicalised_input_ = canonicalised_input_[:j] + line_end_protected_ + canonicalised_input_[
                            j + 1:]
        canonicalised_input_ = canonicalised_input_.replace(';', '\n').replace(line_end_protected_, ';')
        methods_still_possible = True
        methods_started = False
        self['job_type'] = self.with_defaults['job_type']
        for line in canonicalised_input_.split('\n'):
            line = re.sub('basis *,', 'basis=', line, flags=re.IGNORECASE)
            line = re.sub('basis=$,', 'basis=cc-pVDZ-PP', line, flags=re.IGNORECASE)
            group = line.strip()
            if not re.match('.*basis={ *s[pdfghi]* *[,}].*', line, flags=re.DOTALL | re.IGNORECASE):
                line = group.split(line_end_protected_)[0].replace('{', '').strip()
            command = re.sub('[;, !].*$', '', line, flags=re.IGNORECASE).replace('}', '').lower()
            for df_prefix in df_prefixes:
                if command == df_prefix.lower() + 'hf': command = df_prefix.lower() + 'rhf'
                if command == df_prefix.lower() + 'ks': command = df_prefix.lower() + 'rks'
                if command == df_prefix.lower() + 'ldf-ks': command = df_prefix.lower() + 'ldf-rks'
            # print('command', command,'line',line,'group',group)
            for m in _initial_orbital_methods:
                if m.lower() in command.lower() and not any([s + m.lower() in command.lower() for s in ['r', 'u']]):
                    loc = command.lower().index(m.lower())
                    command = re.sub(m.lower(), 'r' + m.lower(), command, flags=re.IGNORECASE)
                    line = re.sub(m.lower(), 'r' + m.lower(), line, flags=re.IGNORECASE)
            if re.match('^orient *, *', line, re.IGNORECASE):
                line = re.sub('^orient *, *', '', line, flags=re.IGNORECASE)
                for orientation_option in _orientation_options.keys():
                    if (line.lower() == _orientation_options[orientation_option].lower()):
                        self['orientation'] = orientation_option
                        break
            elif command.lower() == self.procname:
                pass
            elif command.lower() == 'angstrom':
                self['angstrom'] = True
            elif command.lower() == 'proc':
                self.procname = re.sub('^ *proc *,* *', '', line, flags=re.IGNORECASE)
                # _default_job_type_commands[list(_default_job_type_commands.keys())[0]][0]['command'] = self.procname #TODO do this differently
            elif command.lower() == 'endproc':
                pass
            elif ((command.lower() == 'nosym') or (re.match('^symmetry *, *', line, re.IGNORECASE))):
                line = re.sub('^symmetry *, *', '', line, flags=re.IGNORECASE)
                line = "symmetry," + line
                for symmetry_command in _symmetry_commands.keys():
                    if (line.lower() == _symmetry_commands[symmetry_command]):
                        self['symmetry'] = symmetry_command
                        break
            elif re.match('^dkho *=.*', command, re.IGNORECASE):
                self['hamiltonian'] = _dkho_to_hamiltonian(re.sub('^dkho *= *', '', command, flags=re.IGNORECASE))
            elif line.lower() in properties.values():
                if 'properties' not in self: self['properties'] = []
                self['properties'] += [k for k, v in properties.items() if line.lower() == v]
            elif line.lower().strip().replace('}', '').replace('{', '') in [_local_orbital_types[k]['command'] for k in
                                                                            _local_orbital_types.keys()]:
                for k in _local_orbital_types:
                    if line.lower().strip().replace('}', '').replace('{', '') == _local_orbital_types[k]['command']:
                        if 'orbitals' not in self: self['orbitals'] = []
                        self['orbitals'].append(k)
            elif re.match('^geometry *= *{', group, re.IGNORECASE):
                # print('geometry matched')
                if methods_started: self.data.clear(); return self  # input too complex
                if 'geometry' in self: self.data.clear(); return self  # input too complex
                self['geometry'] = re.sub(';', '\n',
                                          re.sub('^geometry *= *{ *\n*', '', group + '\n', flags=re.IGNORECASE)).strip()
                if '}' in self['geometry']:
                    self['geometry'] = re.sub('}.*$', '', self['geometry']).strip()
                else:
                    geometry_active = True
                # print('self[geometry]',self['geometry'])
            elif geometry_active:
                assert "should not be here" != ""
                self['geometry'] += re.sub(' *[}!].*$', '', line)
                self['geometry'] = self['geometry'].rstrip(' \n') + '\n'
                geometry_active = not re.match('.*}.*', line)
            elif re.match('^geometry *=', line, re.IGNORECASE):
                if methods_started: self.data.clear(); return self  # input too complex
                if 'geometry' in self: self.data.clear(); return self  # input too complex
                self['geometry'] = re.sub('geometry *= *', '', line, flags=re.IGNORECASE)
                self['geometry'] = re.sub(' *!.*', '', self['geometry'])
                # self['geometry_external'] = True
            elif command == 'basis':
                raise ValueError('** warning should not happen basis', line)
            elif re.match('^basis *= *[^{]', line, re.IGNORECASE):
                if methods_started: self.data.clear(); return self  # input too complex
                self['basis'] = {'default': (re.sub(',.*', '', re.sub(' *basis *= *{*(default=)*', '',
                                                                      group.replace('{', '').replace('}', ''),
                                                                      flags=re.IGNORECASE)))}
                fields = line.replace('}', '').split(',')
                self['basis']['elements'] = {}
                for field in fields[1:]:
                    ff = field.split('=')
                    if ff[0].strip(' ')[0] != '!':
                        if len(ff) < 2: self.data.clear(); return self
                        self['basis']['elements'][ff[0][0].upper() + ff[0][1:].lower()] = ff[1].strip('\n ')
                # print('made basis specification',self)
            elif re.match('^basis *=', line, re.IGNORECASE):
                # raise ValueError('unparseable basis', line)
                self.data.clear();
                return self
                pass
            elif re.match('(set,)?[a-z][a-z0-9_]* *=.*$', line, flags=re.IGNORECASE):
                line = re.sub(' *!.*$', '', re.sub('set *,', '', line, flags=re.IGNORECASE)).strip()
                while (
                        newline := re.sub(r'(\[[-0-9.!]+),', r'\1!',
                                          line)) != line: line = newline  # protect eg occ=[3,1,1]
                fields = _split_comma(line)
                for field in fields:
                    key = re.sub(' *=.*$', '', field)
                    value = re.sub('.*= *', '', field)
                    # print('field, key=', key, 'value=', value)
                    if key == 'charge':
                        self['charge'] = int(value)
                    elif key == 'spin' and re.fullmatch(r'\[? *-?\d+ *\]?', value.strip()):
                        self['spin'] = int(value.strip().strip('[]'))  # a single value, however written
                        variables.pop('spin', None)
                    else:
                        if key == 'spin':
                            self.pop('spin', None)  # an array of spins, one for each state, supersedes
                        variables[key] = value.replace('!', ',')  # unprotect
            elif command in _parameter_commands.values():
                spec_field = [k for k, v in _parameter_commands.items() if v == command][0]
                fields = re.sub('^ *' + command.lower() + ' *,*', '', line.strip().lower(), flags=re.IGNORECASE).split(
                    ',')
                self[spec_field] = {
                    field.split('=')[0].strip().lower(): field.split('=')[1].strip().lower() if len(
                        field.split('=')) > 1 else '' for field in fields}
                if '' in self[spec_field]: del self[spec_field]['']

            elif command == 'core':
                self['core_correlation'] = (line + ',').split(',')[1].lower()
            elif command == 'grid' and re.fullmatch(
                    r' *grid *, *gridacc *= *(low|medium|high|veryhigh) *}?', line, flags=re.IGNORECASE):
                self['gridacc'] = line.split('=')[1].strip(' }').lower()
            elif command in [re.sub(r'[,;].*$', '', v[0]) for v in _default_job_type_commands.values() if v]:
                methods_still_possible = False
                if command[:4] == 'freq' and self['job_type'] == 'OPT':
                    self['job_type'] = 'OPT+FREQ'
                    self['job_type_commands'][self['job_type']] = self['job_type_commands'].pop('OPT')
                else:
                    self['job_type'] = \
                        [k for k, v in _default_job_type_commands.items() if
                         v and re.sub(r'[,;].*$', '', v[0]) == command][
                            0]
                    self['job_type_commands'] = {}
                    self['job_type_commands'][self['job_type']] = []
                self['job_type_commands'][self['job_type']].append(
                    line.replace('}', '').replace('{', '').replace(',proc=' + self.procname, ''))
                # print('job_type', self['job_type'])
                # print('job_type_commands', self['job_type_commands'])
            elif methods_still_possible and any([re.fullmatch('{?' + df_prefix + re.escape(method), command,
                                                              flags=re.IGNORECASE) for
                                                 df_prefix
                                                 in df_prefixes
                                                 for method in self.allowed_methods]):
                step = {}
                method_with_options = re.sub('^{', '', re.sub('}$', '', group))
                # print('matched for method; line=',line,'command=',command,'group=',group)
                method_ = command
                if command[:3] == 'df-':
                    self['density_fitting'] = True
                    method_ = command[3:]
                elif command[:4] == 'pno-' or command[:4] == 'ldf-':
                    self['density_fitting'] = True
                elif False and 'density_fitting' in self and self['density_fitting'] and not any(
                        [step_['command'] == command for job_type in _default_job_type_commands for step_ in
                         _default_job_type_commands[job_type]]):  # what was this all about?
                    self.data.clear()
                    return self
                # method_options = (re.sub(';.*$', '', line.lower()).replace('}', '') + ',').split(',', 1)[1]

                # method_options_ = _split_comma(method_options.strip(', \n'))
                # if method_options_ and method_options_[-1] == '': method_options_ = method_options_[:-2]
                # print('method_options_',method_options_)
                if command[:3] == 'df-':  # density_fitting records the prefix, which would otherwise be written twice
                    line = re.sub('^df-', '', line, flags=re.IGNORECASE)
                step = JobStep(line.replace(command, method_).replace('}', '').lower())
                # step['command'] = method_
                # if method_options_:
                #     step['options'] = method_options_
                # TODO parsing of extras from following directives
                # print('group before directives',group)
                # directives = group.replace('}', '').split(';')[1:]
                # print('directives', directives)
                # print('intial step', step)
                # for directive in directives:
                #     cmd, opt = (directive + ',').split(',', 1)
                #     print('cmd',cmd,'opt',opt)
                # opts = {m1.split('=')[0].strip(): (m1.split('=')[1].strip() if len(m1.split('=')) > 1 else '') for
                #         m1 in opt.rstrip(',').split(',')}
                # if '' in opts: del opts['']
                # if 'directives' not in step: step['directives'] = []
                # opts = opt.rstrip(',').split(',')
                # if opts and opts[-1] == '': opts = opts[:-2]
                # d = {'command': cmd}
                # if opts: d['options'] = opts
                # step['directives'].append(d)
                if 'method' not in self:
                    self['method'] = []
                # method_ = command
                # print('step.dump()',step.dump())
                self['method'].append(step.dump().replace('{', '').replace('}', ''))
                methods_started = True
                # print('self[method]', self['method'])
            elif (not methods_still_possible or methods_started) and line:
                if 'epilogue' not in self:
                    self['epilogue'] = []
                self['epilogue'].append(line.replace('}', '').lower())

        if 'job_type_commands' in self and self['job_type_commands'].get('job_type', '') == \
                schema['properties']['job_type_commands']['items'][self['job_type']]['default']:
            self.pop('job_type_commands')
        # if 'method' not in self and 'precursor_methods' in self:
        #     parse_method(self, self['precursor_methods'][-1])
        #     self['precursor_methods'].pop()
        self._drop_cpmcscf()
        self._extract_states(variables)
        self._extract_spaces(variables)
        self._collapse_multireference()
        self._drop_default_reference()
        if variables:
            self['variables'] = variables
        if 'hamiltonian' not in self:
            self['hamiltonian'] = self.basis_hamiltonian
        # self.regularise_procedure_references()

        # spin_ = self.open_shell_electrons
        # print('initial spin_',spin_)
        # if 'variables' in self and 'spin' in self['variables'] and int(self['variables']['spin'])%2 == spin_%2:
        #     spin_ = self['variables']['spin']
        # if 'variables' not in self: self['variables'] = {}
        # self['variables']['spin'] = spin_

        # print('before deduce_job_type', self)
        # self.deduce_job_type()
        # print('after deduce_job_type', self)
        # print('final self',self)
        self.validate()
        return self

    # def regularise_procedure_references(self):
    #     for step in self['steps']:
    #         job_type_commands = [job_type_ste['command'] for job_type_step in _default_job_type_commands.values() for
    #                              job_type_ste
    #                              in job_type_step if
    #                              'command' in job_type_ste and job_type_ste['command'] != self.procname] + [
    #                                 'frequencies']
    #         if 'command' in step.keys() and step['command'] in job_type_commands:
    #             step['options'] = [option for option in step['options'] if
    #                                'proc' not in option] if 'options' in step else []
    #             step['options'].append('proc=' + self.procname)

    def molpro_input(self) -> str:
        r"""
        Create the procedural Molpro input from the declarative specification
        """
        _input = ''
        defaulted_spec = self.with_defaults
        if 'prologue' in self:
            if type(self['prologue']) is list:
                for prologue in self['prologue']:
                    _input += prologue + '\n'
            else:
                _input += self['prologue'] + '\n'

        if 'orientation' in self:
            _input += 'orient,' + _orientation_options[self['orientation']] + '\n'

        if 'symmetry' in self and self['symmetry']:
            _input += _symmetry_commands[self['symmetry']] + '\n'

        if 'angstrom' in self and self['angstrom']:
            _input += 'angstrom' + '\n'

        if 'geometry' in self:
            _geometry = self['geometry'].strip()
            if (os.path.isfile(_geometry) and os.access(_geometry, os.R_OK)) or re.match(r'.*\.(xyz|h5)$',
                                                                                         _geometry) or (
                    _geometry[0] == '{' and _geometry[-1] == '}'):
                _input += 'geometry=' + _geometry + '\n'
            else:
                _input += 'geometry=' + '{' + _geometry + '}' + '\n'

        _job_type = defaulted_spec['job_type']
        if _job_type[:3] == 'OPT':
            if 'geometry_basis' in self:
                _input += self._input_from_basis(self['geometry_basis'])
            elif 'basis' in self:
                _input += self._input_from_basis(self['basis'])
        else:
            if 'basis' in self:
                _input += self._input_from_basis(self['basis'])

        if 'hamiltonian' in self and (self['hamiltonian'][:2] == 'DK' or self['hamiltonian'] == 'X2C'):
            if self['hamiltonian'] == 'X2C':
                _input += 'dkho=101\n'
            else:
                _input += 'dkho=' + (self['hamiltonian'][2:] if len(self['hamiltonian']) > 2 else '2') + '\n'

        if 'gridacc' in self:  # global, so before the set commands and the methods
            _input += '{grid,gridacc=' + self['gridacc'] + '}\n'

        simple_state = self._simple_state_charge_spin()
        if 'charge' in simple_state or 'charge' in self:
            _input += 'set,charge=' + str(simple_state.get('charge', self.get('charge'))) + '\n'

        state_variables = self._states_plan() or {}
        if 'spin' in state_variables:
            _input += 'set,spin=' + state_variables['spin'] + '\n'
        elif 'spin' in simple_state or 'spin' in self:
            _input += 'set,spin=' + str(simple_state.get('spin', self.get('spin'))) + '\n'
        for key in ['symmetry', 'state', 'weight']:
            if key in state_variables:
                _input += 'set,' + key + '=' + state_variables[key] + '\n'

        for key in _space_keys:
            if key in self.get('spaces', {}):
                _input += 'set,' + key + '=[' + ','.join(str(i) for i in self['spaces'][key]) + ']\n'

        if 'variables' in self:
            for k, v in self['variables'].items():
                if v != '':
                    _input += k + '=' + v + '\n'

        if 'properties' in self:
            for p in self['properties']:
                _input += properties[p] + '\n'  # TODO review. It looks wrong

        for typ, command in _parameter_commands.items():
            if typ in self and len(self[typ]) > 0:
                _input += command
                for k, v in self[typ].items():
                    _input += ',' + k.lower() + ('=' + str(v) if str(v) != '' else '')
                _input += '\n'

        if 'core_correlation' in self and 'core' not in self.get('spaces', {}):
            _input += 'core,' + self['core_correlation'] + '\n'

        _job_type_commands = defaulted_spec['job_type_commands'][_job_type]
        if len(_job_type_commands) > 0:
            _input += '\nproc ' + self.procname + '\n'
        _method = self.with_defaults['geometry_method'] if 'geometry_method' in self else self.with_defaults['method']
        _input += self._input_from_method(_method, implied='geometry_method' not in self)

        if len(_job_type_commands) > 0:
            _input += 'endproc\n\n'
            _input += self.procname + '\n\n'
            for step in _job_type_commands:
                _step = JobStep(step)
                if _step.command.strip().lower() == 'optg' and self._tddft_numerical_gradient() \
                        and not any(o.strip().lower() == 'numerical' for o in _step.options):
                    _step.options.append('numerical')
                if 'df-hf' not in step:
                    for option in _step.options:
                        if re.match(r'^proc=.*$', option):
                            _index = step.options.index(option)
                    try:
                        _step.options[_index] = 'proc=' + self.procname
                    except NameError:
                        _step.options.append('proc=' + self.procname)
                _input += _step.dump() + '\n'

        if _job_type[:3] == 'OPT' and (self.with_defaults['method'] != self.with_defaults['geometry_method']
                                       or self.with_defaults['geometry_basis'] != self.with_defaults['basis']
        ):
            if 'geometry_basis' in self and 'basis' in self and self.with_defaults['geometry_basis'] != \
                    self.with_defaults['basis']:
                _input += self._input_from_basis(self['basis'])
            _input += self._input_from_method(self.with_defaults['method'], implied=True)

        if 'extrapolate' in self:
            _input += 'extrapolate,' + self['extrapolate'] + '\n'

        if 'orbitals' in self:
            for k in self['orbitals']:
                if _local_orbital_types[k]['command'].strip(): _input += '{' + _local_orbital_types[k][
                    'command'] + '}\n'

        if 'epilogue' in self:
            if type(self['epilogue']) is list:
                for epilogue in self['epilogue']:
                    _input += epilogue + '\n'
            else:
                _input += self['epilogue'] + '\n'
        return _input.rstrip('\n') + '\n'

    _reference_symmetry = 1  #: the symmetry of the reference state, while states are being extracted
    #: Whether the states are written with program-specific options and directives, such as {cc2,states=[4.1]}, and
    #: not with the system variables. Only set temporarily, by _molpro_input_explicit_states().
    _states_explicit = False

    def _molpro_input_explicit_states(self) -> str:
        r"""The input, with the states written, where that is possible, as program-specific options and directives,
        and not as system variables. This is the form in which the user may have written the states in the first
        place."""
        self._states_explicit = True
        try:
            return self.molpro_input()
        finally:
            self._states_explicit = False

    def _drop_cpmcscf(self):
        r"""Remove the cpmcscf gradient steps, which are generated from the 'states' field."""
        for key in ['method', 'geometry_method']:
            if isinstance(self.get(key), list):
                self[key] = [_without_cpmcscf(step) for step in self[key] if not _cpmcscf_command(step)]
        if isinstance(self.get('epilogue'), list):  # a step after the last method is read as an epilogue
            self['epilogue'] = [step for step in self['epilogue'] if not _cpmcscf_command(step)]
            if not self['epilogue']:
                del self['epilogue']

    def _cpmcscf_step(self) -> str | None:
        r"""The cpmcscf step that is needed for the gradient of a state-averaged MCSCF calculation, which asks for the
        highest state of the last item of the 'states' field. None if there is only one state."""
        if len(self._flat_states()) < 2:
            return None
        last = self['states'][-1] if isinstance(self['states'], list) else self['states']
        return 'cpmcscf,grad,' + str(last.get('number', 1)) + '.' + str(last.get('symmetry', 1))

    def _extract_spaces(self, variables: dict):
        r"""
        Move the variables that define orbital spaces, such as set,frozen=[3,1,2], from variables into the 'spaces'
        field, with lower-case keys. A core space supersedes, and so removes, core_correlation. A variable whose value is not a bracketed list of non-negative integers, no more
        than 8 of them, is left where it is.
        """
        for key in list(variables):
            if key.lower() in _space_keys and re.fullmatch(r'\[ *\d+ *(, *\d+ *){0,7}\]', variables[key].strip()):
                if 'spaces' not in self:
                    self['spaces'] = {}
                self['spaces'][key.lower()] = [int(i) for i in variables[key].strip()[1:-1].split(',')]
                del variables[key]
        if 'core' in self.get('spaces', {}):
            self.pop('core_correlation', None)  # an explicit core space supersedes core_correlation

    def _extract_states(self, variables: dict):
        r"""
        As _extract_states_from_steps, but first looking for a wf directive on a ks or uks step that gives the charge, spin
        and symmetry of the reference state by keywords, as in {uks,pbe0;wf,charge=1,symmetry=2}. If states are
        extracted, the keywords are moved into the top-level 'charge' and 'spin' fields and the first of the 'states'.
        """
        methods = self.get('method')
        reference = None
        if isinstance(methods, list):
            for index, method in enumerate(methods):
                if not _kohn_sham_command(method):
                    continue
                step = JobStep(method)
                for directive in step.directives:
                    match = re.fullmatch(r' *wf *,(.*)', directive, re.IGNORECASE)
                    fields = [f.strip() for f in match.group(1).split(',')] if match else []
                    if fields and all(re.fullmatch(r'(charge|spin|symmetry) *= *-?[0-9]+', f, re.IGNORECASE)
                                      for f in fields):
                        reference = (index, step, directive,
                                     {f.split('=')[0].strip().lower(): int(f.split('=')[1]) for f in fields})
                        break
                break  # only the first ks step is considered
        if reference is None:
            self._extract_states_from_steps(variables)
            return
        index, step, directive, values = reference
        saved = {key: self.get(key) for key in ['charge', 'spin']}
        for key in ['charge', 'spin']:
            if key in values: self[key] = values[key]
        self._reference_symmetry = values.get('symmetry', 1)
        try:
            self._extract_states_from_steps(variables)
        finally:
            self._reference_symmetry = 1
        if 'states' in self:
            step.directives = [d for d in step.directives if d is not directive]
            methods[index] = step.dump(braces=False)
        else:
            for key, value in saved.items():
                if value is None:
                    self.pop(key, None)
                else:
                    self[key] = value

    def _extract_states_from_steps(self, variables: dict):
        r"""
        Move the specification of the states of the first multiconfigurational (multi, casscf, mcscf),
        eom-ccsd or tddft method step into the 'states' field. The states can have been specified either with the
        system variables symmetry, state, weight and spin, or with program-specific options and directives.
        Whatever has been used is removed from the variables, or from the method.
        If the program-specific options and directives cannot be represented faithfully, they are left in place,
        and so are the variables.
        """
        methods = self.get('method')
        if not isinstance(methods, list):
            return
        for index, method in enumerate(methods):
            step = JobStep(method)
            command = step.command.strip().lower()
            if _tddft_command(method):
                if any(re.match(' *states *=', option, re.IGNORECASE) for option in step.options):
                    done = self._extract_tddft_states(index)
                    if done: self._discard_state_variables(variables)
                else:
                    done = self._extract_tddft_states_from_variables(index, variables)
                if done:
                    self._drop_implied_tddft(index)
                    return
            elif command in ['cc2', 'df-cc2']:
                if any(re.match(' *states *=', option, re.IGNORECASE) for option in step.options):
                    done = self._extract_tddft_states(index, cc2=True)
                    if done: self._discard_state_variables(variables)
                    if done:
                        return
                elif not any(re.match(' *triplet *(=|,|$)', option, re.IGNORECASE) for option in step.options):
                    if self._extract_cc2_states_from_variables(variables):
                        return
            elif command == 'ccsd' and index == len(methods) - 1:  # the eom of the last step is implied by states
                eom = [d for d in step.directives if re.match(' *eom *(,|$)', d, re.IGNORECASE)]
                if len(eom) == 1 and re.fullmatch(' *eom *(!.*)?', eom[0], re.IGNORECASE):
                    done = self._extract_eom_states_from_variables(index, variables)
                else:
                    done = self._extract_eom_states(index)
                    if done: self._discard_state_variables(variables)
                if done:
                    return
            elif _multiconfigurational_command(method):
                if any(re.match(' *(wf|state|weight) *(,|$)', d, re.IGNORECASE) for d in step.directives):
                    extracted = self._states_from_directives(step.directives)
                    if extracted is not None and extracted[1]:
                        step.directives, states = extracted
                        if not self._absorb_simple_state(states):
                            self['states'] = states
                        methods[index] = step.dump(braces=False)
                        self._discard_state_variables(variables)
                else:
                    states = self._states_from_variables(variables, 'multi')
                    if states:
                        if not self._absorb_simple_state(states):
                            self['states'] = states
                return  # only the first such step carries the states

    @staticmethod
    def _discard_state_variables(variables: dict):
        r"""Remove the variables that would specify states, for when explicit options or directives take priority."""
        for key in list(variables):
            if key.lower() in ['symmetry', 'state', 'weight'] or (
                    key.lower() == 'spin' and variables[key].strip().startswith('[')):
                del variables[key]

    def _states_from_variables(self, variables: dict, kind: str) -> list[dict] | None:
        r"""
        Interpret the system variables that specify states, removing them from variables if successful.

        For kind 'multi' (MCSCF), symmetry=[s1,s2,...] gives the symmetry of each set of states, state=[n1,n2,...]
        the number of states of each, weight=[...] the weights of all of them in turn, and spin=[m1,m2,...]
        the spin of each set.

        For kind 'eom', 'cc2' and 'tddft', symmetry=[s0,s1,...] is the symmetry of the reference state, followed by
        the symmetries of the excited states; a repeated symmetry requests more states of that symmetry.
        The reference state is assumed to be totally symmetric, and counts as one state of symmetry 1 in the
        'number' of singlet states. spin=[m0,m1,...] is the spin of the reference state,
        followed by that of the excited states, which must either all be m0, or all m0+2 for triplet states.

        :return: The states, or None if the variables are absent or cannot be interpreted.
        """
        def find(name):
            return next((k for k in variables if k.lower() == name), None)

        def as_list(key, cast):
            if key is None:
                return None
            try:
                return [cast(x) for x in variables[key].strip().strip('[]').split(',') if x.strip()]
            except ValueError:
                return None

        symmetry_key, spin_key = find('symmetry'), find('spin')
        symmetries = as_list(symmetry_key, int)
        spins = as_list(spin_key, int)
        if symmetry_key is None and kind == 'multi' and (spins or find('state') is not None):
            symmetries = [1] * max(len(spins or []), len(as_list(find('state'), int) or []), 1)
        if not symmetries or (spin_key is not None and spins is None):
            return None
        consumed = [k for k in (symmetry_key, spin_key) if k is not None]
        if kind == 'multi':
            numbers = [1] * len(symmetries)
            if find('state') is not None:
                given = as_list(find('state'), int)
                if given is None: return None
                numbers[:len(given)] = given[:len(symmetries)]
                consumed.append(find('state'))
            weights = None
            if find('weight') is not None:
                weights = as_list(find('weight'), float)
                if weights is None or len(weights) != sum(numbers): return None
                consumed.append(find('weight'))
            states = []
            for i, symmetry in enumerate(symmetries):
                state = {'symmetry': symmetry}
                if numbers[i] != 1:
                    state['number'] = numbers[i]
                if weights is not None and any(w != 1.0 for w in weights[sum(numbers[:i]):sum(numbers[:i + 1])]):
                    state['weight'] = weights[sum(numbers[:i]):sum(numbers[:i + 1])]
                if spins:
                    state['spin'] = spins[i] if i < len(spins) else spins[0]
                states.append(state)
        else:
            if len(symmetries) < 2:
                return None
            reference_spin = spins[0] if spins else self.open_shell_electrons
            excited_spin = reference_spin
            if spins and len(spins) >= 2:
                if all(m == spins[0] + 2 for m in spins[1:]):
                    excited_spin = reference_spin + 2
                elif any(m != spins[0] for m in spins[1:]):
                    return None
            if spins and spins[0] != self.open_shell_electrons:
                self['spin'] = spins[0]
            states = self._build_states(symmetries[0], [(excited_spin, symmetry) for symmetry in symmetries[1:]])
        for key in consumed:
            del variables[key]
        return states

    def _build_states(self, reference_symmetry: int, excited: list[tuple[int, int]]) -> list[dict]:
        r"""
        Construct the 'states' field from the symmetry of the reference state, which is the first state, and a list
        of the (spin, symmetry) of the excited states. States of the same spin and symmetry are combined into one
        item with a 'number', the reference state's item first and the others sorted.
        """
        reference_spin = self.open_shell_electrons
        entries = [[reference_spin, reference_symmetry, 1]]  # the reference state comes first
        for spin, symmetry in sorted(excited):
            matching = [entry for entry in entries if entry[:2] == [spin, symmetry]]
            if matching:
                matching[0][2] += 1
            else:
                entries.append([spin, symmetry, 1])
        states = []
        for spin, symmetry, number in entries:
            state = {}
            if number > 1: state['number'] = number
            if spin != reference_spin: state['spin'] = spin
            if symmetry != 1 or not state: state['symmetry'] = symmetry
            states.append(state)
        return states

    def _flat_states(self) -> list[tuple[int, int]]:
        r"""
        The (spin, symmetry) of each state in the 'states' field in turn, with items that have a 'number' repeated.
        For the single-reference methods the first of these is the reference state.
        """
        states = self.get('states') or []
        if isinstance(states, dict):
            states = [states]
        reference_spin = self.open_shell_electrons
        return [(state.get('spin', reference_spin), state.get('symmetry', 1))
                for state in states for _ in range(state.get('number', 1))]

    def _excitations_by_spin(self) -> dict:
        r"""
        For the single-reference methods, a dictionary with the spin of the excited states as keys, and as values
        dictionaries of the number of excited states of each irreducible representation of the excitation, which is
        the product of the symmetry of the state and that of the reference.
        """
        flat = self._flat_states()
        result = {}
        for spin, symmetry in flat[1:]:
            irrep = _symmetry_product(flat[0][1], symmetry)
            result.setdefault(spin, {})
            result[spin][irrep] = result[spin].get(irrep, 0) + 1
        return result

    def _drop_implied_tddft(self, index: int):
        r"""
        Remove method step number index if it is a plain tddft following a ks or uks step, since the tddft step is
        implied by the ks step together with excited states in the 'states' field.
        """
        methods = self['method']
        if index > 0 and methods[index].strip().lower() == 'tddft' and _kohn_sham_command(methods[index - 1]):
            del methods[index]

    def _extract_tddft_states_from_variables(self, index: int, variables: dict) -> bool:
        r"""If tddft step number index has no explicit states or triplet option, take the states from the variables."""
        options, entries, triplet = self._split_tddft_options(self['method'][index])
        if triplet is not None:
            return False
        states = self._states_from_variables(variables, 'tddft')
        if not states:
            return False
        self['states'] = states
        return True

    def _extract_cc2_states_from_variables(self, variables: dict) -> bool:
        r"""Take the states of a cc2 or df-cc2 step, which has no explicit states or triplet option, from the variables."""
        states = self._states_from_variables(variables, 'cc2')
        if not states:
            return False
        self['states'] = states
        return True

    def _extract_eom_states_from_variables(self, index: int, variables: dict) -> bool:
        r"""If method step number index is a ccsd with a bare eom directive, take the states from the variables."""
        states = self._states_from_variables(variables, 'eom')
        if not states:
            return False
        step = JobStep(self['method'][index])
        step.directives = [d for d in step.directives if not re.match(' *eom *(,|$)', d, re.IGNORECASE)]
        self['method'][index] = step.dump(braces=False)
        self['states'] = states
        return True

    def _extract_eom_states(self, index: int) -> bool:
        r"""
        If method step number index is a ccsd with a simple eom directive, replace it by the pseudo-method eom-ccsd,
        and move the requested states to the 'states' field.

        The eom directive lists states as -n.sym (the first n states of symmetry sym, counting the ground state
        in symmetry 1), which is also the 'number' of the state in the specification. Anything else in the directive, such as an explicit state or an option,
        is too complicated, and leaves the step as it was.

        :return: whether the step was converted.
        """
        step = JobStep(self['method'][index])
        eom = [d for d in step.directives if re.match(' *eom *,', d, re.IGNORECASE)]
        if len(eom) != 1:
            return False
        excited = []
        for field in re.sub(' *!.*$', '', eom[0]).split(',')[1:]:
            match = re.fullmatch(r' *(-?)([0-9]+)\.([0-9]+) *', field)
            if match is None:
                return False
            number, symmetry = int(match.group(2)), int(match.group(3))
            if match.group(1) != '-' and number != 1 and symmetry != 1:
                return False  # a specific state other than the lowest
            if match.group(1) != '-' and symmetry == 1:
                return False  # state 1.1 is the ground state
            if number < 1 or (symmetry == 1 and number == 1):
                return False
            excited += [(self.open_shell_electrons, _symmetry_product(self._reference_symmetry, symmetry))] * (
                    number - (1 if symmetry == 1 else 0))
        if not excited:
            return False
        step.directives = [d for d in step.directives if d is not eom[0]]
        self['method'][index] = step.dump(braces=False)
        self['states'] = self._build_states(self._reference_symmetry, excited)
        return True

    @staticmethod
    def _split_tddft_options(step: str) -> tuple[list[str], list[str] | None, int | None]:
        r"""
        Analyse the options of a tddft step.

        :return: the options other than states and triplet; the entries of the states list, or None if there is not
            exactly one states option; the value of the triplet option, or None if absent.
        """
        options = []
        entries = None
        triplet = None
        for option in _split_bracket_protected_string(','.join(JobStep(step).options)):
            match = re.fullmatch(r' *states *= *\[(.*)\] *', option, re.IGNORECASE)
            if match and entries is None:
                entries = [e.strip() for e in match.group(1).split(',')]
            elif match:
                return [], None, None  # more than one
            elif re.fullmatch(r' *triplet *= *[01] *', option, re.IGNORECASE):
                triplet = int(option.split('=')[1])
            elif re.fullmatch(r' *triplet *', option, re.IGNORECASE):
                triplet = 1
            elif option.strip():
                options.append(option.strip())
        return options, entries, triplet

    def _extract_tddft_states(self, index: int, cc2: bool = False) -> bool:
        r"""
        If method step number index is a tddft with a simple states option, move the requested states to the
        'states' field. The step immediately following, if it is a tddft with the same other options, is treated
        in the same way, so that a pair of steps for singlets and triplets is read as a single set of states.

        States are given as -n.sym, ie the first n excitations of symmetry sym. The reference state is the first
        of the 'states', and has the symmetry self._reference_symmetry.

        :return: whether the step was converted.
        """
        methods = self['method']
        excited = []
        first_options = None
        count = 0
        command_test = _cc2_command if cc2 else _tddft_command
        while index + count < len(methods) and command_test(methods[index + count]):
            options, entries, triplet = self._split_tddft_options(methods[index + count])
            if not entries or (count > 0 and options != first_options):
                break
            new_excited = []
            for entry in entries:
                match = re.fullmatch(r'([0-9]+)\.([0-9]+)' if cc2 else r'-([0-9]+)\.([0-9]+)', entry)
                if match is None or int(match.group(1)) < 1:
                    return False if count == 0 else self._finish_tddft(index, count, first_options, excited, cc2)
                new_excited += [(self.open_shell_electrons + (2 if triplet else 0),
                                 _symmetry_product(self._reference_symmetry, int(match.group(2))))] * int(match.group(1))
            first_options = options
            excited += new_excited
            count += 1
        return self._finish_tddft(index, count, first_options, excited, cc2)

    def _finish_tddft(self, index, count, options, excited, cc2: bool = False) -> bool:
        if count == 0:
            return False
        command = JobStep(self['method'][index]).command.strip() if cc2 else 'tddft'
        self['method'][index:index + count] = [command + (',' + ','.join(options) if options else '')]
        self['states'] = self._build_states(self._reference_symmetry, excited)
        return True

    def _tddft_steps(self, step: str) -> list[str]:
        r"""
        Expand a tddft step without a states option into one step for each spin present in the 'states' field.
        Any other step is returned as it is.
        """
        if not _tddft_command(step) or not self.get('states'):
            return [step]
        options, entries, triplet = self._split_tddft_options(step)
        if entries is not None:
            return [step]
        by_spin = self._excitations_by_spin()
        if not by_spin:
            return [step]
        reference_spin = self._flat_states()[0][0]
        return [','.join(['tddft', 'states=[' + ','.join('-' + str(n) + '.' + str(k) for k, n in sorted(irreps.items()))
                          + ']'] + options + (['triplet=1'] if spin == reference_spin + 2 else []))
                for spin, irreps in sorted(by_spin.items())]

    def _cc2_steps(self, step: str) -> list[str]:
        r"""
        Expand a cc2 step without a states option into one step for each spin present in the 'states' field,
        with program-specific states and triplet options. Any other step is returned as it is.
        """
        if not _cc2_command(step) or not self.get('states'):
            return [step]
        options, entries, triplet = self._split_tddft_options(step)
        if entries is not None or triplet is not None:
            return [step]
        by_spin = self._excitations_by_spin()
        if not by_spin:
            return [step]
        reference_spin = self._flat_states()[0][0]
        command = JobStep(step).command.strip()
        exgrad = self._cc2_exgrad() if self.with_defaults['job_type'][:3] == 'OPT' else None
        steps = [[command, 'states=[' + ','.join(str(n) + '.' + str(k) for k, n in sorted(irreps.items()))
                  + ']'] + options + (['triplet'] if spin == reference_spin + 2 else [])
                 for spin, irreps in sorted(by_spin.items())]
        if exgrad is not None and not any(o.strip().lower().startswith('exgrad') for o in options):
            steps[-1].append('exgrad=' + exgrad)
        return [','.join(s) for s in steps]

    def _tddft_entries(self) -> int:
        r"""The number of entries in the 'states' field, if a Kohn-Sham method uses them for tddft, otherwise 0."""
        states = self.get('states')
        if not states or 'tddft' not in self._state_step_kinds():
            return 0
        return len(states) if isinstance(states, list) else 1

    def _tddft_numerical_gradient(self) -> bool:
        r"""Whether tddft excited states of more than one entry of the 'states' field need numerical gradients."""
        return self._tddft_entries() > 1

    def _tddft_analytic_gradient(self) -> bool:
        r"""Whether the gradient of a tddft excited state, from a single entry of the 'states' field, is analytic."""
        return self._tddft_entries() == 1 and self._cc2_exgrad() is not None

    def _cc2_exgrad(self) -> str | None:
        r"""The x.y of the exgrad option of cc2 for the gradient of the highest state in the 'states' field, as for
        cpmcscf. y is the symmetry of the excitation, and x the number of the state among the excited states of
        that symmetry, so that for y=1 it is the number of the state in the symmetry of the reference, minus 1.
        None if there is no excited state."""
        flat = self._flat_states()
        if len(flat) < 2:
            return None
        spin, symmetry = flat[-1]
        irrep = _symmetry_product(flat[0][1], symmetry)
        return str(self._excitations_by_spin()[spin][irrep]) + '.' + str(irrep)

    def _eom_ccsd_step(self, step: str, bare: bool = False) -> str:
        r"""
        Convert the pseudo-method eom-ccsd to a ccsd step with an eom directive.

        :param bare: If true, the states are specified through system variables, and the eom directive has no
            arguments. Otherwise it is derived from the 'states' field.
        """
        irreps = {}
        for counts in self._excitations_by_spin().values():
            for k, n in counts.items():
                irreps[k] = irreps.get(k, 0) + n
        # the ground state is counted in the totally symmetric irrep
        entries = ['-' + str(n + (1 if k == 1 else 0)) + '.' + str(k) for k, n in sorted(irreps.items())]
        js = JobStep(step)
        js.command = 'ccsd'
        js.directives = [d for d in js.directives if d.strip()] + [
            'eom' if bare or not entries else 'eom,' + ','.join(entries)]
        return js.dump(braces=False)

    def _absorb_simple_state(self, states: list[dict]) -> bool:
        r"""
        If states describes a plain single-state calculation of symmetry 1, express it through the top-level
        'charge' and 'spin' fields, setting them only if they differ from their defaults.

        :return: whether this was possible, in which case self has been updated and no 'states' field is needed.
        """
        if len(states) != 1:
            return False
        state = states[0]
        if state.get('symmetry', 1) != 1 or state.get('number', 1) != 1 or state.get('weight', [1.0]) != [1.0]:
            return False
        charge = state.get('charge', self.get('charge', 0))
        if 'charge' in self and charge != self['charge']:
            return False
        nuclear_charge = self._nuclear_charge()
        default_spin = (nuclear_charge - charge) % 2 if nuclear_charge is not None else None
        spin = state.get('spin', self.get('spin', default_spin))
        if 'spin' in self and spin != self['spin']:
            return False
        if charge != 0:
            self['charge'] = charge
        if spin is not None and spin != default_spin:
            self['spin'] = spin
        return True

    def _states_from_directives(self, directives: list[str]):
        r"""
        Interpret wf, state and weight directives.

        :return: (the remaining directives, the list of states), or None if the directives are too complicated.
        """
        nuclear_charge = self._nuclear_charge()
        default_charge = self.get('charge', 0)
        remaining = []
        states = []
        for directive in directives:
            directive = re.sub(' *!.*$', '', directive).strip()
            if not directive:
                continue
            fields = [f.strip() for f in directive.split(',')]
            command = fields[0].lower()
            if command == 'wf':
                try:
                    values = [int(f) for f in fields[1:]]
                except ValueError:
                    return None
                if len(values) > 3:
                    return None
                state = {}
                if len(values) > 0:
                    if nuclear_charge is None:
                        return None
                    if nuclear_charge - values[0] != default_charge:
                        state['charge'] = nuclear_charge - values[0]
                if len(values) > 1:
                    state['symmetry'] = values[1]
                if len(values) > 2:
                    state['spin'] = values[2]
                states.append(state)
            elif command in ('state', 'weight'):
                if not states:
                    return None
                try:
                    if command == 'state':
                        if len(fields) != 2:
                            return None
                        states[-1]['number'] = int(fields[1])
                    else:
                        weights = [float(f) for f in fields[1:]]
                        if not weights:
                            return None
                        states[-1]['weight'] = weights
                except ValueError:
                    return None
            elif states:
                return None  # some other directive belonging to a wf block
            else:
                remaining.append(directive)
        return remaining, states

    def _wf_directives(self, step: str) -> list[str]:
        r"""
        The wf, state and weight directives to be appended to a multiconfigurational method step,
        constructed from the 'states' field. This is used only when the states cannot be specified through
        system variables, for example because they differ in charge.
        """
        if any(re.match(' *wf *,', d, re.IGNORECASE) for d in JobStep(step).directives):
            return []
        states = self.get('states')
        if not states:
            return []  # spin and charge are specified through variables
        if isinstance(states, dict):
            states = [states]
        directives = []
        for state in states:
            directives += self._state_directives(state)
        return directives

    def _state_directives(self, state: dict) -> list[str]:
        r"""The wf, state and weight directives for one item of the 'states' field."""
        nuclear_charge = self._nuclear_charge()
        directives = []
        if True:
            charge = state.get('charge', self.get('charge', 0))
            spin = state.get('spin', self.get('spin'))
            if spin is None and nuclear_charge is not None:
                spin = (nuclear_charge - charge) % 2
            if nuclear_charge is not None:
                fields = [str(nuclear_charge - charge), str(state.get('symmetry', 1))]
                if spin is not None:
                    fields.append(str(spin))
            else:  # number of electrons is unknown, so use keywords
                fields = []
                if 'symmetry' in state:
                    fields.append('sym=' + str(state['symmetry']))
                if spin is not None:
                    fields.append('spin=' + str(spin))
            if fields:
                directives.append('wf,' + ','.join(fields))
            if 'number' in state:
                directives.append('state,' + str(state['number']))
            if 'weight' in state:
                directives.append('weight,' + ','.join(f'{w:g}' for w in state['weight']))
        return directives

    def _drop_default_reference(self):
        r"""
        Remove a bare rhf step that precedes a method that needs a Hartree-Fock reference, since the reference
        is implied by that method and is written again, as rhf, when the input is generated.
        """
        methods = self.get('method')
        if isinstance(methods, list) and len(methods) > 1 and methods[0].strip().lower() == 'rhf' \
                and _reference_dependent_command(methods[1]):
            self['method'] = methods[1:]

    def _collapse_multireference(self):
        r"""
        The inverse of _expand_multireference: replace the bare mcscf step and the multireference steps that follow it
        by a single plain multireference step (mrci, nevpt2, caspt2), provided that expanding that step again
        reproduces exactly what was there, so that nothing hand-written is lost.
        """
        methods = self.get('method')
        if not isinstance(methods, list):
            return
        generated = bool(self.get('states'))
        for i, step in enumerate(methods):
            if step.strip().lower() != 'mcscf' or i + 1 >= len(methods) \
                    or not _multireference_command(methods[i + 1], generated):
                continue
            head = methods[i + 1].split('\n')[0].strip().lower()
            j = i + 1
            while j < len(methods) and _multireference_command(methods[j], generated) \
                    and methods[j].split('\n')[0].strip().lower() == head:
                j += 1
            candidate = methods[:i] + [methods[i + 1].split('\n')[0].strip()] + methods[j:]
            if self._expand_multireference(candidate, False) == methods:
                self['method'] = candidate
            return

    def _multireference_expandable(self, steps: list[str]) -> bool:
        generated = bool(self.get('states'))
        if not generated and any(_multiconfigurational_command(s) for s in steps):
            return False  # written by hand, with its own MCSCF step
        return any(_multireference_command(s, generated) for s in steps)

    def _expand_multireference(self, steps: list[str], by_variables: bool) -> list[str]:
        r"""
        Replace each plain multireference step (mrci, nevpt2, caspt2) by an MCSCF step, which covers all the states,
        followed by a multireference step for each item of the 'states' field, with explicit wf and state directives.
        An MCSCF step that is already there is used, and multireference steps that have been generated from the
        'states' field already are regenerated, so that the result is the same however many there are.
        """
        if not self._multireference_expandable(steps):
            return steps
        generated = bool(self.get('states'))
        states = self.get('states') or [{}]
        if isinstance(states, dict):
            states = [states]
        reference_spin = self.open_shell_electrons
        any_spin_needed = any(st.get('spin', self.get('spin', reference_spin)) != reference_spin for st in states)
        result = []
        multi_done = any(_multiconfigurational_command(step) for step in steps)
        for index, step in enumerate(steps):
            if not _multireference_command(step, generated):
                result.append(step)
                continue
            if index > 0 and _multireference_command(steps[index - 1], generated) and steps[index - 1].split(
                    '\n')[0].strip().lstrip('{').lower() == step.split('\n')[0].strip().lstrip('{').lower():
                continue  # one of a run of generated steps, which are all regenerated together
            if not multi_done:
                multi_done = True
                result.append('mcscf')
            if not self.get('states'):
                result.append(step)  # the default state, which needs no wf or state directive
                continue
            js = JobStep(step.strip().lstrip('{').rstrip('}'))
            for state in states:
                number = state.get('number', 1)
                spin = state.get('spin', self.get('spin', self.open_shell_electrons))
                directives = [('wf,charge=' + str(state.get('charge', self.get('charge', 0)))
                               + ',symmetry=' + str(state.get('symmetry', 1))
                               + (',spin=' + str(spin) if any_spin_needed else '')),
                              'state,' + str(number)]
                result.append('\n'.join([js.dump(braces=False).split('\n')[0]]
                                        + ([] if generated else js.directives)
                                        + directives))
        return result

    def _input_from_basis(self, basis) -> str:
        _input = 'basis=' + basis['default']
        if 'elements' in basis:
            for e, b in basis['elements'].items():
                if b:
                    _input += ',' + e + '=' + b
        _input += '\n'
        return _input

    def _state_step_kinds(self) -> set:
        r"""The kinds ('multi', 'eom', 'cc2', 'tddft') of method step that use the 'states' field."""
        kinds = set()
        defaulted = self.with_defaults
        for key in ['geometry_method', 'method']:
            steps = defaulted.get(key, [])
            steps = [steps] if isinstance(steps, str) else steps
            for step in self._with_implied_response_step(steps) if key == 'method' else _expand_tddft(steps):
                if _multiconfigurational_command(step) or _multireference_command(step, bool(self.get('states'))):
                    kinds.add('multi')
                elif _eom_ccsd_command(step):
                    kinds.add('eom')
                elif _cc2_command(step) and self._split_tddft_options(step)[1] is None:
                    kinds.add('cc2')
                elif _tddft_command(step) and self._split_tddft_options(step)[1] is None:
                    kinds.add('tddft')
        return kinds

    def _simple_state_charge_spin(self) -> dict:
        r"""
        If no method step uses the 'states' field, but it describes a single state of symmetry 1, the charge and
        spin of that state, as for the top-level fields.
        """
        states = self.get('states')
        if isinstance(states, dict):
            states = [states]
        if not states or len(states) != 1 or self._state_step_kinds():
            return {}
        state = states[0]
        if state.get('symmetry', 1) != 1 or state.get('number', 1) != 1:
            return {}
        return {k: state[k] for k in ['charge', 'spin'] if k in state}

    def _states_plan(self) -> dict | None:
        r"""
        How the 'states' field is to be written.

        :return: A dictionary of the system variables (symmetry, spin, state, weight) that specify the states,
            as strings, or None if they are to be written as program-specific options and directives. The latter is
            necessary if the states cannot be specified with variables, or if the method has more than one
            kind of step that uses states.
        """
        states = self.get('states')
        if isinstance(states, dict):
            states = [states]
        if not states or self._states_explicit:
            return None
        kinds = self._state_step_kinds()
        if len(kinds) != 1:
            return None
        kind = kinds.pop()
        reference_spin = self.open_shell_electrons

        def numbers(list_):
            return ','.join(str(i) for i in list_)

        if kind == 'multi':
            if any('charge' in state for state in states):
                return None
            variables = {'symmetry': [], 'spin': [], 'state': [], 'weight': []}
            for state in states:
                number = state.get('number', 1)
                variables['symmetry'].append(state.get('symmetry', 1))
                variables['spin'].append(state.get('spin', reference_spin))
                variables['state'].append(number)
                weight = state.get('weight', [1.0] * number)
                if len(weight) != number:
                    return None
                variables['weight'] += weight
            if len(states) == 1 and variables['symmetry'] == [1] and variables['state'] == [1] \
                    and variables['spin'] == [reference_spin] and 'weight' not in states[0]:
                return {}  # just the default state, which needs nothing to be said, and cannot be read back
            if all(n == 1 for n in variables['state']):
                del variables['state']
            if all(m == reference_spin for m in variables['spin']):
                del variables['spin']  # only needed if some state has a different spin
            if 'weight' in variables and all('weight' not in state for state in states):
                del variables['weight']
            return {k: '[' + ','.join(f'{x:g}' if k == 'weight' else str(x) for x in v) + ']'
                    for k, v in variables.items()}
        flat = self._flat_states()
        if len(flat) < 2:
            return {}  # no excited states requested, so Molpro uses its defaults
        symmetry = [s for _, s in flat]
        spin = [m for m, _ in flat]
        if len(set(spin[1:])) > 1:
            return None  # singlets and triplets need separate steps
        result = {'symmetry': '[' + numbers(symmetry) + ']'}
        if any(m != reference_spin for m in spin):  # singlets are the default
            result['spin'] = '[' + numbers(spin) + ']'
        return result

    def _with_implied_response_step(self, steps: list[str]) -> list[str]:
        r"""
        If the 'states' field asks for excited states, and the method has no step that uses states, supply the
        response step that is implied by the last step: a tddft step after ks or uks, or eom for a final ccsd
        step, which becomes the pseudo-method eom-ccsd. (A cc2 step needs nothing added.)
        """
        steps = _expand_tddft(steps)
        if not self.get('states') or not steps or len(self._flat_states()) < 2:
            return steps
        if any(_multiconfigurational_command(step) or _eom_ccsd_command(step) or _cc2_command(step)
               or _tddft_command(step) for step in steps):
            return steps
        if _kohn_sham_command(steps[-1]):
            return steps + ['tddft']
        last = JobStep(steps[-1])
        if last.command.strip().lower() == 'ccsd':
            last.command = _eom_ccsd_method
            return steps[:-1] + [last.dump(braces=False)]
        return steps

    def _input_from_method(self, method, implied: bool = False) -> str:
        _input = ''
        if type(method) is str:
            method = [method]
        method = [_without_cpmcscf(step) for step in method if not _cpmcscf_command(step)]
        method = self._with_implied_response_step(method) if implied else _expand_tddft(method)
        if method and _reference_dependent_command(method[0]):
            method = ['rhf'] + list(method)
        multiconfigurational_done = False
        by_variables = self._states_plan() is not None
        multireference = self._multireference_expandable(method)
        method = self._expand_multireference(method, by_variables)
        if not by_variables:
            method = [expanded for step in method for tddft_step in self._tddft_steps(step)
                      for expanded in self._cc2_steps(tddft_step)]
        for step in method:
            _input += '{'
            if 'density_fitting' in self and self['density_fitting'] and step.lower()[:4] != 'pno-' and \
                    step.lower()[:4] != 'ldf-' and step.lower().split('\n')[0].split(',')[0] != 'mrci':
                _input += 'df-'
            if by_variables and _cc2_command(step) and self.with_defaults['job_type'][:3] == 'OPT':
                lines = step.split('\n')  # exgrad follows the states, so any that was read from the input is replaced
                lines[0] = re.sub(r',\s*exgrad\s*=[^,;]*', '', lines[0], flags=re.IGNORECASE)
                if exgrad := self._cc2_exgrad():
                    lines[0] += ',exgrad=' + exgrad
                step = '\n'.join(lines)
            if _tddft_command(step) and self.with_defaults['job_type'][:3] == 'OPT' and self._tddft_analytic_gradient():
                lines = step.split('\n')  # gradvec follows the states, so any that was read from the input is replaced
                lines[0] = re.sub(r',\s*gradvec\s*=[^,;]*', '', lines[0], flags=re.IGNORECASE)
                lines[0] += ',gradvec=' + self._cc2_exgrad().split('.')[0]
                step = '\n'.join(lines)
            _input += self._eom_ccsd_step(step, by_variables) if _eom_ccsd_command(step) else step
            if not by_variables and not multiconfigurational_done and _multiconfigurational_command(step):
                multiconfigurational_done = True
                _input += ''.join('\n' + directive for directive in self._wf_directives(step))
            if False:  # TODO don't lose this logic
                if 'options' in step:
                    numerical_options = []
                    for option in step['options']:
                        if re.match('[0123456789]+', option):
                            numerical_options.append(option)
                    other_options = step['options'][len(numerical_options):]
                    other_options.sort()
                    step['options'] = numerical_options + other_options
                    for option in step['options']:
                        _input += ',' + str(option)
                if 'directives' in step:
                    for directive in step['directives']:
                        _input += ';' + directive['command']
                        if 'options' in directive:
                            for option in directive['options']:
                                _input += ',' + str(option)
            if not multireference and _multiconfigurational_command(step) and (cpmcscf := self._cpmcscf_step()):
                _input += '\n' + cpmcscf  # the gradient of a state-averaged calculation
            _input += '}\n'
        return _input

    def set_job_type(self, new_job_type):
        if self['job_type'] == new_job_type: return
        self['job_type'] = new_job_type
        if 'steps' not in self: self['steps'] = []
        old_len = len(self['steps'])
        new_steps = [
                        step for step in self['steps']
                        if
                        step['command'].lower() not in [s['command'].lower() for j in _default_job_type_commands for s
                                                        in
                                                        _default_job_type_commands[j]]
                    ] + _default_job_type_commands[new_job_type]
        for new_step in new_steps:
            for step in self['steps']:
                if step['command'].lower() == new_step['command'].lower() and 'options' in step:
                    new_step['options'] = step['options']
        self['steps'] = new_steps

    @property
    def method(self) -> str:
        r"""
        The single method implemented by the job, represented as the Molpro input command name that implements it.
        """
        methods = []
        defaulted_spec = self.with_defaults
        if 'method' in defaulted_spec:
            methods = defaulted_spec['method']
        if type(methods) is str:
            return methods.replace('\n', ';').split(';')[0].split(',')[0]
        else:
            return methods[-1].replace('\n', ';').split(';')[0].split(',')[0]

    @method.setter
    def method(self, method: str):
        if method is None or method == '' or (self.method is not None and method.lower() == self.method.lower()): return
        if method.lower() not in [m.lower() for m in self._hartree_fock_methods]:
            self['method'] = ['rhf' if method[0].lower() != 'u' else 'uhf', method.lower()]
        else:
            self['method'] = method.lower()

    @property
    def method_options(self) -> str:
        r"""The options for a single-method job
        """
        _command = self.method.split(',')[0].split(';')[0]
        if 'method' not in self:
            return []
        for step in self['method'] if type(self['method']) is list else [self['method']]:
            js = JobStep(step)
            if js.command == _command:
                return js.options
        return []

    @method_options.setter
    def method_options(self, options):
        if 'method' not in self:
            self['method'] = self.with_defaults['method']
        _command = self.method.split(',')[0].split(';')[0]
        if not isinstance(self['method'], list):
            self['method'] = [self['method']]
        for index, step in enumerate(self['method']):
            js = JobStep(step)
            if js.command == _command:
                js.options = [k + '=' + v for k, v in options.items()] if type(options) is not list else options
                self['method'][index] = js.dump().replace('{', '').replace('}', '')
        if len(self['method']) == 1:
            self['method'] = self['method'][0]

    @property
    def basis_quality(self) -> int:
        r"""The cardinal number of the basis set used in the job. If not a correlation-consistent basis set, returns 0."""
        quality_letters = {2: 'D', 3: 'T', 4: 'Q', 5: '5', 6: '6', 7: '7'}
        if 'basis' in self:
            bases = [self['basis']['default']]
            if 'elements' in self['basis']: bases += self['basis']['elements'].values()
            qualities = []
            for basis in bases:
                quality = 0
                for q, l in quality_letters.items():
                    if re.match(r'.*V\(?.*' + l, basis, flags=re.IGNORECASE): quality = q
                qualities.append(quality)
            if all(quality == qualities[0] for quality in qualities):
                return qualities[0]
        return 0

    @property
    def basis_hamiltonian(self) -> str:
        """The hamiltonian for which the orbital basis set is designed"""
        result = 'AE'
        for v, k in _hamiltonians.items():
            if k and 'basis' in self and 'default' in self['basis'] and k['basis_string'] in \
                    self['basis']['default']: result = v
        if 'variables' in self and 'dkho' in self['variables']:
            result = _dkho_to_hamiltonian(self['variables']['dkho'])
        return result

    @property
    def basis_hamiltonian_conflicts(self) -> list[tuple[str, str]]:
        """Orbital basis sets that are inconsistent with a scalar-relativistic (DK, DK3 or X2C) hamiltonian.

        Such a hamiltonian requires that every all-electron atom uses a basis set designed for it. Pseudopotential
        (-PP) sets are accepted, since the core is then treated by the ECP.

        :return: list of (element range or 'default', basis set) pairs that conflict; empty if there is no conflict
         or the hamiltonian is not relativistic.
        """
        hamiltonian = self.get('hamiltonian', self.basis_hamiltonian)
        if hamiltonian not in ('DK', 'DK3', 'X2C') or 'basis' not in self:
            return []
        bases = {'default': self['basis'].get('default', '')}
        bases.update(self['basis'].get('elements', {}))
        suffix = _hamiltonians[hamiltonian]['basis_string'].lower()
        pp_suffix = _hamiltonians['PP']['basis_string'].lower()
        return [(k, v) for k, v in bases.items() if v and not v.lower().endswith((suffix, pp_suffix))]

    _last_density_functional = 'LDA'

    @property
    def density_functional(self) -> str:
        """For a Kohn-Sham calculation, the name of the density functional used"""
        if 'method' not in self or not self['method']:
            return None
        methods = self['method'] if type(self['method']) is list else [self['method']]
        js = JobStep(methods[0])
        if js.command not in ['ks', 'rks', 'uks']:
            return None
        if not js.options or '=' in js.options[0]:  # no functional, only options such as gridacc=high
            return self._last_density_functional
        self._last_density_functional = js.options[0].upper()
        return js.options[0].upper()

    @density_functional.setter
    def density_functional(self, density_functional):
        if 'method' not in self or not self['method']:
            return
        methods = self['method'] if type(self['method']) is list else [self['method']]
        js = JobStep(methods[0])
        if js.command not in ['ks', 'rks', 'uks']:
            return
        if js.options and '=' not in js.options[0]:
            js.options[0] = density_functional
        else:
            js.options = [density_functional] + js.options
        methods[0] = js.dump().replace('{', '').replace('}', '')
        self['method'] = methods if len(methods) > 1 else methods[0]

    #: The levels of accuracy of the integration grid of a Kohn-Sham calculation, the values of the gridacc option
    grid_accuracies = ['low', 'medium', 'high', 'veryhigh']
    #: The accuracy of the grid if the gridacc option is not given
    default_grid_accuracy = 'medium'

    @property
    def gridacc(self) -> str | None:
        """For a Kohn-Sham calculation, the global level of accuracy of the integration grid, in lower case; the default
        accuracy if it is not given. None if the method is not Kohn-Sham.

        It is written as {grid,gridacc=...} before the methods, so that the ground and excited states of the
        calculation use the same grid. For compatibility, a gridacc option on the Kohn-Sham command is also read."""
        js = self._kohn_sham_step()
        if js is None:
            return None
        if 'gridacc' in self:
            return self['gridacc']
        for option in js.options:
            match = re.fullmatch(r' *gridacc *= *(\w+) *', option, re.IGNORECASE)
            if match:
                return match.group(1).lower()
        return self.default_grid_accuracy

    @gridacc.setter
    def gridacc(self, accuracy):
        """Set the global grid accuracy. The default accuracy, or None, removes it, since it is what Molpro does
        without it. Any gridacc option on the Kohn-Sham command is removed, since the setting is made globally. Does
        nothing if the method is not Kohn-Sham."""
        js = self._kohn_sham_step()
        if js is None:
            return
        if any(re.fullmatch(r' *gridacc *=.*', o, re.IGNORECASE) for o in js.options):
            js.options = [o for o in js.options if not re.fullmatch(r' *gridacc *=.*', o, re.IGNORECASE)]
            methods = self['method'] if type(self['method']) is list else [self['method']]
            methods[0] = js.dump().replace('{', '').replace('}', '')
            self['method'] = methods if len(methods) > 1 else methods[0]
        if accuracy and str(accuracy).lower() != self.default_grid_accuracy:
            self['gridacc'] = str(accuracy).lower()
        else:
            self.pop('gridacc', None)

    def _kohn_sham_step(self) -> 'JobStep | None':
        """The first method step, if it is a Kohn-Sham step"""
        if 'method' not in self or not self['method']:
            return None
        methods = self['method'] if type(self['method']) is list else [self['method']]
        js = JobStep(methods[0])
        return js if js.command in ['ks', 'rks', 'uks'] else None

    @property
    def open_shell_electrons(self) -> int:
        r"""
        The number of open-shell electrons in the molecule's normal state.  This will typically be 0 or 1, but for some special cases (eg atoms) might be higher.
        """
        if 'spin' in self:
            return self['spin']
        nuclear_charge = self._nuclear_charge()
        if nuclear_charge is None: return 0
        charge = self['charge'] if 'charge' in self else 0
        total_electrons = nuclear_charge - charge
        electrons = total_electrons % 2
        # implementing default spin > 1 is tricky because of handling of input files that do not contain spin specification
        # print('Electrons: ' + str(electrons))
        return electrons

    def _nuclear_charge(self) -> int | None:
        """The sum of the nuclear charges of the geometry, or None if there is no geometry."""
        # TODO set up a cache if input has not changed and geometry file has not changed
        if 'geometry' not in self: return None
        try:
            with open(pathlib.Path(self.directory if self.directory is not None else '.') / self['geometry'],
                      'r') as f:
                geometry = ''.join(f.readlines())
        except:
            geometry = self['geometry']
        # print('geometry',geometry)
        line_number = 0
        start_line = 1
        total_nuclear_charge = 0
        for line in geometry.replace(';', '\n').split('\n'):
            line_number += 1
            if line.strip().isdigit() and line_number == 1: start_line = 3
            if line_number >= start_line and line.strip():
                word = re.sub(r'\s+', ',', line.strip()).split(',')[0]
                word = re.sub(r'\d.*$', '', word[0].upper() + word[1:].lower())
                try:
                    atomic_number = periodic_table.index(word) + 1
                except ValueError:
                    atomic_number = 0
                total_nuclear_charge += atomic_number
        return total_nuclear_charge

    def polish(self):
        """Ensure that the job specification is valid and complete"""
        self._clean_coupled_cluster_property_input()

    def _clean_coupled_cluster_property_input(self):
        for step_index, step in enumerate(self.job_steps):
            # print('clean_coupled_cluster_property_input, step',step)
            if step.command.lower()[:4] in ['ccsd', 'bccd', 'qcisd']:
                for index, directive in enumerate(step.directives):
                    _directive = JobStep(directive)
                    if _directive.command.lower() == 'expec':
                        operator = _directive.options[0].lower().replace('expec,', '')
                        property = [k for k, v in properties.items() if v == 'gexpec,' + operator][0]
                        if 'properties' in self and property not in \
                                self['properties']:
                            # step.directives.remove(_directive)
                            step.directives.pop(index)
                        self.set_job_step(step, step_index)
                if 'properties' in self:
                    for property in self['properties']:
                        cmd = properties[property]
                        operator = cmd.lower().replace('gexpec,', '').strip()
                        directive = 'expec,' + operator
                        if directive not in step.directives:
                            step.directives.append(directive)
                            self.set_job_step(step, step_index)


def canonicalise(input):
    result = re.sub('\n}', '}',
                    re.sub(' *= *', '=',
                           re.sub('{\n', r'{',
                                  re.sub('\n+', '\n',
                                         re.sub(' *, *', ',',
                                                input.replace(';',
                                                              '\n')))))).rstrip(
        '\n ').lstrip(
        '\n ') + '\n'
    result = re.sub(',+}', '}', result)
    # push variable assignments below geometry=file.xyz to hack compatibility with gmolpro guided
    # print('before hack', result)
    # hack for gmolpro geomtyp:
    old_result = ''
    while (old_result != result):
        old_result = result
        result = re.sub('(\\w+=\\w+)\n(orient,mass)', '\\2\n\\1', result, flags=re.MULTILINE | re.IGNORECASE)
    old_result = ''
    while (old_result != result):
        old_result = result
        result = re.sub('(\\w+=\\w+)\n(nosym)', '\\2\n\\1', result, flags=re.MULTILINE | re.IGNORECASE)
    old_result = ''
    while (old_result != result):
        old_result = result
        result = re.sub('(\\w+=\\w+)\n(geometry=[\\w.{}]*)', '\\2\n\\1', result, flags=re.MULTILINE | re.IGNORECASE)
    old_result = ''
    while (old_result != result):
        old_result = result
        result = re.sub('(\\w+=\\w+)\n(basis={[^\n]*})', '\\2\n\\1', result,
                        flags=re.MULTILINE | re.IGNORECASE | re.DOTALL)
    # print('after 1st hack', result)
    match = re.search(r'^ *proc +([a-z0-9]+)', result, flags=re.MULTILINE | re.IGNORECASE)
    if match:
        procname = match.group(1)
        result = re.sub('\n' + procname + '\n', '\n', result, flags=re.MULTILINE | re.IGNORECASE)
    result = re.sub('(dkho=\\d)\n(geomtyp=xyz)', '\\2\n\\1', result, flags=re.MULTILINE | re.IGNORECASE)
    # hack for gmolpro-style frequencies:
    # print('after 2nd hack', result)
    result = result.replace('{FREQ}', '{frequencies\nthermo}')
    result = re.sub('basis={\n', 'basis={', result, flags=re.IGNORECASE | re.DOTALL)
    # print('after 3rd hack', result)
    new_result = ''
    in_group = False
    for line in re.sub('set[, ]', '', result.strip(), flags=re.IGNORECASE).split('\n'):

        if not in_group:
            in_group = '{' in line
        # transform out alternate formats of basis
        line = re.sub('basis *, *', 'basis=', line.rstrip(' ,'), flags=re.IGNORECASE)
        line = re.sub('basis= *{(.*)} *(!.*)?$', r'basis=\1 \2', line, flags=re.IGNORECASE)
        line = re.sub('basis= *default *= *', r'basis=', line, flags=re.IGNORECASE).lower()
        line = re.sub(' *!.*$', '', line)
        for cmd in ['hf', 'ks']:
            for bra in ['', '{']:
                line = re.sub('^ *' + bra + ' *' + cmd, bra + 'r' + cmd, line,
                              flags=re.IGNORECASE)  # TODO unify with following

        # transform out alternate spin markers
        # for m in initial_orbital_methods:
        #     line = re.sub('r' + m, m, line, flags=re.IGNORECASE)
        # transform in alternate spin markers
        for m in _initial_orbital_methods:
            line = re.sub('^{' + m, '{r' + m.lower(), line, flags=re.IGNORECASE)

        if line.lower().strip() in _job_type_aliases.keys(): line = _job_type_aliases[line.lower().strip()]
        if line.lower().strip() in _symmetry_command_aliases.keys():
            line = _symmetry_command_aliases[line.lower().strip()]
        line = line.replace('!', '&&&&&')  # protect trailing comments
        while (newline := re.sub(r'(\[[0-9!]+),', r'\1!', line)) != line: line = newline  # protect eg occ=[3,1,1]
        if re.match(r'[a-z][a-z0-9_]* *= *\[?[!a-z0-9_. ]*\]? *,', line, flags=re.IGNORECASE):
            line = line.replace(',', '\n')
        line = re.sub(' *}', '}', line)
        line = re.sub('{ *', '{', line)
        line = line.replace('!', ',').strip() + '\n'  # unprotect
        line = line.replace('&&&&&', '!').strip() + '\n'  # unprotect
        # print('line before bracketing',line, in_group)
        if line.strip() and line.strip()[0] != '{' and not re.match(r'^ *\w+ *=', line) and not in_group and not any(
                [v in line for v in _parameter_commands.values()]):
            comment_split = line.split('!')
            line = '{' + comment_split[0].strip() + '}'  # + (comment_split[1] if len(comment_split) > 1 else '')
        # print('line after bracketing',line)
        in_group = in_group and not '}' in line
        if line.strip('\n') != '':
            new_result += line.strip('\n ') + '\n'
    return new_result.strip('\n ') + '\n'


def equivalent(input1, input2, debug=False):
    # states can be written either with variables or with program-specific options and directives, and either
    # is equivalent to the specification
    if isinstance(input1, InputSpecification):
        return equivalent(input1.molpro_input(), input2, debug) or (
                'states' in input1 and equivalent(input1._molpro_input_explicit_states(), input2, debug))
    if isinstance(input2, InputSpecification):
        return equivalent(input1, input2.molpro_input(), debug) or (
                'states' in input2 and equivalent(input1, input2._molpro_input_explicit_states(), debug))
    if debug:
        _logger.debug('equivalent: input1=', input1)
        _logger.debug('equivalent: input2=', input2)
        _logger.debug('equivalent: canonicalise(input1)=', canonicalise(input1))
        _logger.debug('equivalent: canonicalise(input2)=', canonicalise(input2))
        _logger.debug('will return this', canonicalise(input1).lower() == canonicalise(input2).lower())
    return canonicalise(input1).lower() == canonicalise(input2).lower()


def _split_comma(string):
    string_ = string
    string__ = re.sub(r'(\[.*),(.*\])', r'\1@@@\2', string_)
    while string__ != string_:
        string_ = string__
        string__ = re.sub(r'(\[.*),(.*\])', r'\1@@@\2', string_)
    return [field.replace('@@@', ',') for field in (string__.split(','))]
