import json
import os
import re
import string
import unittest

import jsonschema

from pymolpro import molpro_input
from pymolpro.molpro_input import equivalent, canonicalise, InputSpecification, _supported_methods
import pytest

class TestMolproInput(unittest.TestCase):
    pass

@pytest.fixture
def methods():
    molpro_input._supported_methods = ['RHF', 'CCSD', 'RKS', 'CASSCF', 'MCSCF', 'MRCI', 'CASPT2', 'UHF', 'UKS', 'OCC', 'OPTG',
                                       'FREQUENCIES', 'THERMO']
    return molpro_input._supported_methods
    # yield supported_methods


def test_file(methods, tmpdir):
    test_file = tmpdir / 'test-molpro_input.inp'
    test_text = 'Geometry={F;H,F,1.7};geometry=hf.xyz;basis=cc-pVTZ !some comment;rhf\nccsd\n'
    with open(test_file, 'w') as f:
        f.write(test_text)
    assert InputSpecification(test_text).without_defaults == InputSpecification(test_file).without_defaults


def test_create_input(methods):
    for spec in [
        {'geometry': 'F\nH,F,1.7',
         'basis': {'default': 'cc-pVTZ', 'elements': {}},
         # 'steps': [{'command': 'rks', 'options': ['b3lyp']}, {'command': 'ccsd'}],
         'method': ['rks,b3lyp', 'ccsd'],
         'hamiltonian': 'AE',
         },
        {'geometry': 'F\nH,F,1.7',
                   'basis': {'default': 'cc-pVTZ', 'elements': {}},
                   # 'steps': [{'command': 'rks', 'options': ['b3lyp']}, {'command': 'ccsd'}],
                   'method': ['rks,b3lyp', 'ccsd'],
                   'hamiltonian': 'DK',
                   },
    ]:
        specification = InputSpecification(specification=spec)

        # print('initial specification',specification)
        # print('created input',specification.molpro_input(),'---')
        # print('new_specification', InputSpecification(specification.molpro_input()))
        assert InputSpecification(specification.molpro_input()).with_defaults == specification.with_defaults
        assert InputSpecification(specification.molpro_input()).without_defaults == specification.without_defaults

    for input in [
        'Geometry={F;H,F,1.7};basis={default=cc-pVTZ,h=cc-pVDZ} !some comment;{ks,b3lyp};{ccsd}\n',
        'Geometry={F;H,F,1.7};basis={default=cc-pVTZ,h=cc-pVDZ} !some comment;{ks,b3lyp};ccsd\n',
        'Geometry={\nF;H,F,1.7};basis={default=cc-pVTZ,h=cc-pVDZ} !some comment;{ks,b3lyp};ccsd\n',
        'Geometry={\nF;H,F,1.7\n};basis={default=cc-pVTZ,h=cc-pVDZ} !some comment;{ks,b3lyp};ccsd\n',
        'Geometry={\nF\nH,F,1.7\n};basis={default=cc-pVTZ,h=cc-pVDZ} !some comment;{ks,b3lyp};ccsd\n',
        'geometry={\nHe\n}\nhf',
        'geometry={\nHe\n}\nhf\nccsd',
        'geometry=thing.xyz;rhf',
        'geometry={H};uhf',
        'geometry={H};{uhf}',
        'geometry={H};{rhf}',
        'geometry={H};{hf}',
        'geometry={H};{uks,b3lyp};ccsd',
        'geometry={H};{rks,b3lyp};ccsd',
        'geometry={H};{ks,b3lyp};ccsd',
        'geometry={H};uks,b3lyp;ccsd',
        'geometry={H};uks,b3lyp',
        'geometry={H};rks,b3lyp',
        'geometry={H};ks,b3lyp',
        'geometry={H};rhf;ccsd,option1,option2=thing,,',
        'geometry={H};ks,b3lyp,option1,option2,,',
        # 'geometry={F;H,F,1.7};basis\ndefault=cc-pvtz\nBe=svp\nend\nrhf;ccsd'
        'geometry={F;H,F,1.732};basis=6-31G*;;proc ansatz;{ks,B3LYP};endproc; {optg,savexyz=optimised.xyz,proc=ansatz};{frequencies,proc=ansatz;thermo}',
    ]:
        # print('new one---\n',input)
        specification = InputSpecification(input)
        regenerated_input = specification.molpro_input()
        regenerated_specification = InputSpecification(regenerated_input)
        assert regenerated_specification.without_defaults == specification.without_defaults
        if not equivalent(regenerated_input, input):
            print('input', input)
            print('specification', specification)
            print('regenerated_specification', regenerated_specification)
            print('regenerated_input', regenerated_input)
            canonicalised_input = canonicalise(input)
            print('canonicalised input', canonicalised_input, type(canonicalised_input))
            canonicalised_regenerated_input = canonicalise(regenerated_input)
            print('canonicalised regenerated_input', canonicalised_regenerated_input,
                  type(canonicalised_regenerated_input))
            assert canonicalised_input == canonicalised_regenerated_input


def test_recreate_input(methods):
    for input in [
        'geometry={Ne};basis={sp,ne,cc-pvdz;c};{df-rhf}',
    ]:
        specification = InputSpecification(input)
        assert 'basis' not in specification
        assert 'variables' not in specification
    for input in [
        'geomtyp=xyz;geometry={Ne};basis={default=cc-pV(T+d)Z-PP};gprint,basis;{df-rhf}',
        'geometry={\nHe\n}\nhf',
        'geometry={\nHe\n}\nhf\nccsd',
        'geometry={\nHe\n}\nhf\nccsd\n\n',
        'geometry={He}\nhf\nccsd\n\n',
        '\ngeometry={\nB\nH B 2.2\n}\nocc,5,1,1,context=mcscf\nrhf\ncasscf\nmrci',
        'geometry={He};rks,b3lyp',
        'geometry={He};{rks,b3lyp}',
        'geometry=newnewnew.xyz\nbasis=cc-pVTZ-PP\nrhf',
        'geometry=wed.xyz\nbasis=cc-pVTZ-PP\nset,charge=1,spin=1,thing=whatsit\nxx=yy,p=q\nrhf',
        'geometry={Ne};proc doit;{rhf};ccsd;endproc;{frequencies,proc=doit;thermo,temp=298;another}',
        'symmetry,nosym;geometry=ChemSpider-937.xyz;basis=cc-pV(T+d)Z-PP;gexpec,qm;gthresh,energy=1e-14;{df-rhf}',
        'geometry={Ne};basis=cc-pV(T+d)Z-PP;gprint,basis;{df-rhf}',
        'geometry={Ne;He,Ne,2};basis={default=cc-pV(T+d)Z-PP,He=vdz(s)};gprint,basis;{df-rhf}',
        'geometry={Ne};basis=cc-pV(T+d)Z-PP;gexpec,sm;{df-rhf}',
        'geometry={Ne};basis=cc-pV(T+d)Z-PP;charge=1;gexpec,sm;{df-rhf}',
        'geometry={N};spin=3;{df-rhf}',
        'geometry={N};charge=1;spin=2;{df-rhf}',
    ]:
        specification = InputSpecification(input)
        regenerated_input = specification.molpro_input()
        regenerated_specification = InputSpecification(regenerated_input)
        if not equivalent(regenerated_input, input) or regenerated_specification != specification:
            print('specification', specification)
            print('regenerated_specification', regenerated_specification)
            print('input', input)
            print('regenerated_input', regenerated_input)
            print('canonicalised input', canonicalise(input))
            print('canonicalised regenerated_input', canonicalise(regenerated_input))
        assert canonicalise(regenerated_input) == canonicalise(input)
        assert regenerated_specification == specification


def test_variables(methods):
    test_text = 'spin=2,charge=1! comment\nset,occ=[3,1,1] ! comments\n;Geometry={F;H,F,1.7};basis={default=cc-pVTZ,h=cc-pVDZ}\n{ks,b3lyp}!some comment;ccsd\n'
    specification = InputSpecification(test_text)
    # print('original input', test_text)
    # print('parsed specification', specification)
    # print('recreated input', create_input(specification))
    # print('parsed recreated input', InputSpecification(create_input(specification)))
    assert InputSpecification(specification.molpro_input()) == specification
    assert specification['spin'] == 2
    assert specification['spaces'] == {'occ': [3, 1, 1]} and 'variables' not in specification


def test_too_complex(methods):
    for test_text in [
        # 'geometry=a.xyz;geometry=b.xyz',
        # 'geometry=b.xyz;hf;ccsd;hf',
        'geometry=c.xyz;hf;basis=cc-pvtz;ccsd',
    ]:
        assert InputSpecification(test_text) == {}


def test_canonicalise(methods):
    for given, expected in {
        'geometry={\nHe\n}': 'geometry={he}\n',
        'a\n\n\nb\n': '{a}\n{b}\n',
        'basis={\ndefault=cc-pVTZ,h=cc-pVDZ\n} !some comment': 'basis=cc-pvtz,h=cc-pvdz !some comment\n',
        'basis={\ndefault=cc-pVTZ,h=cc-pVDZ\n} !some comment': 'basis=cc-pvtz,h=cc-pvdz\n',
    }.items():
        assert canonicalise(given) == expected
    for test_text in [
        'geometry={He}\nhf',
    ]:
        assert equivalent(test_text, InputSpecification(test_text).molpro_input())


def test_basis_qualities(methods):
    for test, quality in {
        'basis=cc-pVDZ': 2,
        'basis={default=cc-pVDZ}': 2,
        'basis={default=cc-pVDZ,H=cc-pVDZ}': 2,
        'basis={default=cc-pVTZ,H=cc-pVDZ}': 0,
    }.items():
        assert InputSpecification(test).basis_quality == quality


def test_basis_variants(methods):
    for test, outcome in {
        'basis=cc-pVDZ': 'basis=cc-pVDZ',
        'basis,cc-pVDZ': 'basis=cc-pVDZ',
        'basis=default=cc-pVDZ': 'basis=cc-pVDZ',
        'basis={default=cc-pVDZ}': 'basis=cc-pVDZ',
        'basis={cc-pVDZ}': 'basis=cc-pVDZ',
        'basis,default=cc-pVDZ': 'basis=cc-pVDZ',
        'basis,cc-pVDZ,h=cc-pVDZ(s)': 'basis=cc-pVDZ,H=cc-pVDZ(s)',
        'basis,cc-pVDZ,zR=cc-pVDZ(s),h=cc-pVTZ': 'basis=cc-pVDZ,Zr=cc-pVDZ(s),H=cc-pVTZ',
        'basis={cc-pVDZ,zR=cc-pVDZ(s),h=cc-pVTZ}': 'basis=cc-pVDZ,Zr=cc-pVDZ(s),H=cc-pVTZ',
    }.items():
        assert outcome in InputSpecification(test).molpro_input()


def test_method(methods):
    for test, outcome in {
        # '': None,
        'rhf': 'rhf',
        'rhf;ccsd': 'ccsd',
        'rhf;ccsd;optg;frequencies': 'ccsd',
        'rhf;ccsd;{optg};frequencies': 'ccsd',
        'rhf;ccsd;mrci;{optg};frequencies': 'mrci',
    }.items():
        specification = InputSpecification(test)
        assert specification.method == outcome
        for method in ['rhf', 'ccsd', 'ks']:
            specification.method = method
            assert specification.method == method


def test_method_options(methods):
    for test, outcome in {
        '': 'hf',
        'rhf': 'rhf',
        'rhf;ccsd': 'ccsd',
        'rhf;ccsd;optg;frequencies': 'ccsd',
        'rhf;ccsd;{optg};frequencies': 'ccsd',
        'rhf;ccsd;mrci;{optg};frequencies': 'mrci',
    }.items():
        specification = InputSpecification(test)
        assert specification.method == outcome
        if specification.method is not None:
            options = {'option1': 'value1', 'option2': 'value2'}
            specification.method_options = options
            assert specification.method_options == [k + '=' + v for k, v in options.items()]


def test_job_type(methods):
    for test, outcome in {
        '': 'SP',
        'rhf': 'SP',
        'rhf;ccsd': 'SP',
        'proc ansatz;rhf;ccsd;endproc;optg,proc=ansatz;frequencies,proc=ansatz': 'OPT+FREQ',
        'proc ansatz;rhf;ccsd;endproc;{optg,proc=ansatz};frequencies,proc=ansatz': 'OPT+FREQ',
        'proc ansatz;rhf;ccsd;mrci;endproc;{optg,proc=ansatz};frequencies,proc=ansatz': 'OPT+FREQ',
        'proc ansatz;rhf;ccsd;{optg};mrci;endproc;frequencies,proc=ansatz': 'OPT+FREQ',  # TODO really?
    }.items():
        specification = InputSpecification(test)
        assert specification['job_type'] == outcome
        for method in ['rhf', 'ccsd', 'ks']:
            specification.method = method
            assert specification['job_type'] == outcome
        for jt in molpro_input._default_job_type_commands:
            specification['job_type'] = jt
            assert specification['job_type'] == jt


def test_density_functional(methods):
    for test, outcome in {
        '': None,
        'hf': None,
        'ks': 'LDA',
        'rks,b3lyp': 'B3LYP',
        'rks,b3lyp,a=b': 'B3LYP',
    }.items():
        specification = InputSpecification(test)
        assert specification.density_functional == outcome
        if specification.density_functional:
            specification.density_functional = 'PBE'
            assert specification.density_functional == 'PBE'


def test_open_shell_electrons(methods, tmpdir):
    for test, outcome in {
        'geometry={He}': 0,
        'geometry={Li}': 1,
        'geometry={1;;Li 0 0 0}': 1,
        'geometry={2;;Li 0 0 0;H 1 0 0}': 0,
        'geometry={2;;Be 0 0 0;H 1 0 0}': 1,
        'geometry={N}': 1,
        'geometry={C}': 0,
        'geometry={C;He,C,1}': 0,
    }.items():
        specification = InputSpecification(test)
        # print(specification)
        assert specification.open_shell_electrons == outcome
        open_shell_xyz_file = tmpdir / 'open_shell_electrons.xyz'
        with open(open_shell_xyz_file, 'w') as f:
            f.write(re.sub('.*{(.*)}.*', r'\1', test))
        specification = InputSpecification(re.sub('{.*}', str(open_shell_xyz_file), test))
        assert specification.open_shell_electrons == outcome
        os.remove(open_shell_xyz_file)


def test_json():
    from jsonschema import validate
    good_strings = [
        '{}',
        '{"geometry":"He", "method":"hf"}',
        '{"geometry":"He", "method":"hf", "basis": {"default":"cc-pvdz"}}',
        '{"geometry":"He", "method":"hf", "basis": {"default":"cc-pvdz", "elements":{}}}',
        '{"geometry":"He", "method":"hf", "basis": {"default":"cc-pvdz", "elements":{"Cu":"cc-pVTZ-PP","Zn":"cc-pVTZ"}}}',
        '{"geometry":"He", "method": "hf", "hamiltonian":"PP"}',
        '{"geometry":"He", "method": "hf", "hamiltonian":"AE"}',
        '{"geometry":"He", "method": "hf", "orientation":"mass"}',
        '{ "method": [ "rhf",  "mp2"], "symmetry": "none", "geometry": "PubChem-962.xyz", "basis": {"default": "cc-pV(T+d)Z", "elements": {}}, "density_fitting": true, "orbitals": ["ibo", "pipek", "nbo", "boys"], "hamiltonian": "AE"}',
    ]
    good_strings.append(json.dumps(dict(molpro_input.InputSpecification('geometry={He}'))))
    bad_strings = [
        '{"geometry":"He", "hamiltonian":"pp"}',
        '{"geometry":"He", "orientation":"Mass"}',
        '{"geometry":"He", "method":"hf", "basis": {"defaul":"cc-pvdz"}}',
        '{"geometry":"He", "method":"hf", "basis": {"default":"cc-pvdz", "elements":["Cu","cc-pVTZ-PP"]}}',
        '{"geometry":"He", "method":"hf", "basis": {"default":"cc-pvdz", "elements":{"Cu":1,"Zn":2}}}',
        '{ "method": [ "rhf",  "mp2"], "symmetry": "none", "geometry": "PubChem-962.xyz", "basis": {"default": "cc-pV(T+d)Z", "elements": {}}, "density_fitting": true, "orbitals": ["ibo", "pipek", "nbo", "ibo"], "hamiltonian": "AE"}',
    ]
    for string in good_strings:
        obj = json.loads(string)
        # print('string', string)
        # print('obj',obj)
        validate(instance=obj, schema=(molpro_input.schema))
        # print(molpro_input.InputSpecification(specification=obj).molpro_input())
    for string in bad_strings:
        with pytest.raises(jsonschema.exceptions.ValidationError) as excinfo:
            obj = json.loads(string)
            # print('string', string)
            # print('obj',obj)
            validate(instance=obj, schema=(molpro_input.schema))
    # print('schema',schema['properties']['orientation']['enum'])


def test_input_from_json():
    tests = {
        '{"geometry":"F;H,F,1.7", "method":"hf"}': 'geometry={f;h,f,1.7};{hf}',
        '{"geometry":"F;H,F,1.7", "geometry_basis":{"default":"cc-pVDZ"}, "geometry_method":"ks,b3lyp", "basis":{"default":"cc-pVTZ"}, "method": "mp2", "job_type": "OPT"}': 'geometry={f;h,f,1.7};basis=cc-pvdz;proc ansatz;{ks,b3lyp};endproc;{optg,savexyz=optimised.xyz,proc=ansatz}; basis=cc-pvtz;hf; mp2',
        '{"geometry":"F;H,F,1.7", "geometry_method":"ks,b3lyp", "basis":{"default":"cc-pVTZ"}, "method": "mp2", "job_type": "OPT"}': 'geometry={f;h,f,1.7};basis=cc-pvtz;proc ansatz;{ks,b3lyp};endproc;{optg,savexyz=optimised.xyz,proc=ansatz}; hf; mp2',
        '{"geometry":"F;H,F,1.7", "geometry_basis":{"default":"6-31G*"}, "geometry_method":"ks,b3lyp", "extrapolate":"basis=cc-pVTZ:cc-pVQZ", "method": "mp2", "job_type": "OPT"}': 'geometry={f;h,f,1.7};basis=6-31G*;proc ansatz;{ks,b3lyp};endproc;{optg,savexyz=optimised.xyz,proc=ansatz}; hf; mp2; extrapolate,basis=cc-pVTZ:CC-pVQZ',
    }
    for test, expected in tests.items():
        specification = molpro_input.InputSpecification(specification=test)
        generated = specification.molpro_input()
        assert canonicalise(generated) == canonicalise(expected)


def test_keyval():
    tests = {
        'method=ccsd': '{"method" :\n"ccsd"}',
        'geometry="F;H,F,1.732"': '{"geometry":"F;H,F,1.732"}',
        'geometry="F;H,F,1.732", method=ccsd"': '{"geometry":"F;H,F,1.732","method":"ccsd"}',
        'geometry="F;H,F,1.732", method=ccsd,basis=cc-pvdz': '{"geometry":"F;H,F,1.732", "method":"ccsd", "basis":{"default" : "cc-pvdz"}}',
        'geometry="F;H,F,1.732", method=ccsd,basis="cc-pvdz"': '{"geometry":"F;H,F,1.732", "method":"ccsd", "basis":{"default" : "cc-pvdz"}}',
        'geometry="F;H,F,1.732", method=ccsd,basis="cc-pvdz,Cu=cc-vtz"': '{"geometry":"F;H,F,1.732", "method":"ccsd", "basis":{"default" : "cc-pvdz","elements":{"Cu":"cc-vtz"}}}',
        'geometry="F;H,F,1.732", method=ccsd,basis="cc-pvdz,Ni=cc-pvqz,Cu=cc-vtz"': '{"geometry":"F;H,F,1.732", "method":"ccsd", "basis":{"default" : "cc-pvdz","elements":{"Ni":"cc-pvqz","Cu":"cc-vtz"}}}',
    }
    for test in tests:
        converted = molpro_input._convert_keyval_to_json(test)
        assert re.sub(r'\s+', '', converted) == re.sub(r'\s+', '', tests[test])
        jsonschema.validate(instance=json.loads(converted), schema=molpro_input.schema)

def test_charge():
    input='geometry={He};charge=1;rhf'
    specification = molpro_input.InputSpecification(input)
    specification['charge'] = 2
    assert(canonicalise(specification.molpro_input()) == canonicalise(input.replace('charge=1', 'charge=2')))
    specification['charge'] = 0
    assert(canonicalise(specification.molpro_input()) == canonicalise(input.replace('charge=1', 'charge=0')))
    del specification['charge']
    assert(canonicalise(specification.molpro_input()) == canonicalise(input.replace('charge=1;', '')))


@pytest.mark.parametrize('hamiltonian,dkho,basis_suffix', [
    ('DK', '2', 'DK'),
    ('DK3', '3', 'DK3'),
    ('X2C', '101', 'X2C'),
])
def test_all_electron_relativistic_hamiltonian(methods, hamiltonian, dkho, basis_suffix):
    assert hamiltonian in molpro_input.hamiltonians()
    # hamiltonian inferred from the basis name, and dkho written on output
    from_basis = InputSpecification('geometry={He};basis=cc-pVTZ-' + basis_suffix + ';rhf')
    assert from_basis['hamiltonian'] == hamiltonian
    assert 'dkho=' + dkho + '\n' in from_basis.molpro_input()
    # hamiltonian inferred from an explicit dkho, and round-trips through the generated input
    from_dkho = InputSpecification('geometry={He};basis=cc-pVTZ-' + basis_suffix + ';dkho=' + dkho + ';rhf')
    assert from_dkho['hamiltonian'] == hamiltonian
    regenerated = InputSpecification(from_dkho.molpro_input())
    assert regenerated['hamiltonian'] == hamiltonian
    assert 'dkho=' + dkho + '\n' in regenerated.molpro_input()
    # setting the hamiltonian directly
    direct = InputSpecification('geometry={He};basis=cc-pVTZ-' + basis_suffix + ';rhf')
    direct['hamiltonian'] = hamiltonian
    assert 'dkho=' + dkho + '\n' in direct.molpro_input()
    jsonschema.validate(instance=json.loads(json.dumps(dict(direct))), schema=molpro_input.schema)


def test_legacy_dkho_1_is_dk(methods):
    specification = InputSpecification('geometry={He};basis=cc-pVTZ-DK;dkho=1;rhf')
    assert specification['hamiltonian'] == 'DK'
    assert 'dkho=2\n' in specification.molpro_input()


_job_step_input = 'geometry={he}\nbasis=cc-pvdz\n\nproc ansatz\n{df-rhf}\n{df-ccsd}\nendproc\n\nansatz\n\n{optg,savexyz=o.xyz,proc=ansatz}\n'


@pytest.mark.parametrize('index,expected', [
    (1, '{df-ccsd,gradient=1e-5}'),
    (2, '{optg,savexyz=o.xyz,gradient=1e-5,proc=ansatz}'),
])
def test_set_job_step(index, expected):
    spec = InputSpecification(_job_step_input)
    step = spec.job_steps[index]
    step.options = step.options + ['gradient=1e-5']
    spec.set_job_step(step, index)
    assert expected in spec.molpro_input()
    assert 'gradient=1e-5' in spec.job_steps[index].options
    assert all('gradient' not in o for i, s in enumerate(spec.job_steps) if i != index for o in s.options)


def test_set_job_step_out_of_range():
    spec = InputSpecification(_job_step_input)
    with pytest.raises(IndexError):
        spec.set_job_step(spec.job_steps[0], 3)


def test_epilogue_after_single_point_method():
    text = 'geometry={he}\nbasis=cc-pvdz\nhf\nput,xml,,noskipvirt\n'
    spec = InputSpecification(text)
    assert spec['epilogue'] == ['put,xml,,noskipvirt']
    assert equivalent(text, spec)
    assert spec.molpro_input().endswith('put,xml,,noskipvirt\n')


def test_basis_hamiltonian_conflicts(methods):
    def spec(basis, hamiltonian=None):
        result = InputSpecification('geometry={Ga,Cl};basis=' + basis + ';rhf')
        if hamiltonian: result['hamiltonian'] = hamiltonian
        return result

    assert spec('cc-pVTZ-DK').basis_hamiltonian_conflicts == []
    assert spec('cc-pVTZ').basis_hamiltonian_conflicts == []
    # DK3 must not be mistaken for DK, whose name is a prefix of it
    assert spec('cc-pVTZ-DK3').basis_hamiltonian_conflicts == []
    assert spec('cc-pVTZ-DK', 'DK3').basis_hamiltonian_conflicts == [('default', 'cc-pVTZ-DK')]
    assert spec('cc-pVTZ', 'X2C').basis_hamiltonian_conflicts == [('default', 'cc-pVTZ')]
    mixed = spec('cc-pVTZ-X2C')
    mixed['basis']['elements'] = {'Ga': 'cc-pVTZ', 'Cl': 'cc-pVTZ-X2C', 'Br': 'cc-pVTZ-PP'}
    assert mixed.basis_hamiltonian_conflicts == [('Ga', 'cc-pVTZ')]


def test_states(methods):
    methods.append('MULTI')
    text = 'geometry={n;n,n,1.4}\nbasis=vdz\n{hf}\n{multi\nocc,3,1,1\nwf,14,1,0\nstate,3\nweight,1,1,0.5\nwf,14,4,2}\n'
    spec = InputSpecification(text)
    assert spec['method'] == ['hf', 'multi\nocc,3,1,1']
    assert spec['states'] == [{'symmetry': 1, 'spin': 0, 'number': 3, 'weight': [1.0, 1.0, 0.5]},
                              {'symmetry': 4, 'spin': 2}]
    spec.validate()
    # states are written with variables
    written = spec.molpro_input()
    assert 'set,spin=[0,2]\nset,symmetry=[1,4]\nset,state=[3,1]\nset,weight=[1,1,0.5,1]\n' in written
    assert '{multi\nocc,3,1,1\ncpmcscf,grad,1.4}' in written
    assert InputSpecification(written)['states'] == spec['states']
    assert InputSpecification(written).molpro_input() == written
    # states that differ in charge need the program-specific wf directive
    spec = InputSpecification(specification={'geometry': 'n\nn,n,1.4', 'method': ['hf', 'multi'],
                                             'states': [{'charge': 1, 'spin': 1}, {'symmetry': 2}]})
    spec.validate()
    assert '{multi\nwf,13,1,1\nwf,14,2,0\ncpmcscf,grad,1.2}' in spec.molpro_input()
    assert InputSpecification(spec.molpro_input())['states'] == [{'charge': 1, 'symmetry': 1, 'spin': 1},
                                                                 {'symmetry': 2, 'spin': 0}]


def test_spin_and_charge_variables_for_mcscf(methods):
    # no wf directive is needed
    spec = InputSpecification(specification={'geometry': 'He', 'method': ['hf', 'casscf'], 'spin': 2, 'charge': 1})
    assert spec.molpro_input() == 'geometry={He}\nset,charge=1\nset,spin=2\n{hf}\n{casscf}\n'


def test_states_from_variables(methods):
    methods.append('MULTI')
    spec = InputSpecification('geometry={n;n,n,1.4}\nset,symmetry=[1,4]\nset,spin=[0,2]\nset,state=[3,1]\n'
                              '{hf}\n{multi;occ,3,1,1}\n')
    assert spec['states'] == [{'symmetry': 1, 'number': 3, 'spin': 0}, {'symmetry': 4, 'spin': 2}]
    assert 'variables' not in spec
    # a simple case does not need states
    spec = InputSpecification('geometry={n;n,n,1.4}\nset,symmetry=[1]\nset,spin=[2]\n{hf}\n{multi;occ,3,1,1}\n')
    assert 'states' not in spec and spec['spin'] == 2 and 'variables' not in spec
    # explicit directives take priority, and variables are then irrelevant
    spec = InputSpecification('geometry={n;n,n,1.4}\nset,symmetry=[1,4]\n{hf}\n{multi;wf,14,2,0}\n')
    assert spec['states'] == [{'symmetry': 2, 'spin': 0}] and 'variables' not in spec


def test_complicated_wf_left_alone(methods):
    text = 'geometry={he}\n{hf}\n{casscf\nwf,2,1,0\nweight,all,3}\n'
    spec = InputSpecification(text)
    assert 'states' not in spec
    assert 'weight,all,3' in spec.molpro_input()


def test_simple_state_becomes_spin_and_charge(methods):
    base = 'geometry={n;n,n,1.4}\n{hf}\n{casscf\nocc,3,1,1\n%s}\n'
    spec = InputSpecification(base % 'wf,14,1,0')  # all defaults
    assert 'states' not in spec and 'spin' not in spec and 'charge' not in spec
    spec = InputSpecification(base % 'wf,14,1,2\nstate,1')  # triplet N2
    assert 'states' not in spec and spec['spin'] == 2 and 'charge' not in spec
    spec = InputSpecification(base % 'wf,13,1,1')  # N2+
    assert 'states' not in spec and spec['charge'] == 1 and 'spin' not in spec
    for complicated in ['wf,14,2,0', 'wf,14,1,0\nstate,2', 'wf,14,1,0\nwf,14,1,2']:
        assert 'states' in InputSpecification(base % complicated)


def test_eom_ccsd(methods):
    spec = InputSpecification(specification={'geometry': 'F\nH F 0.92', 'method': ['hf', 'eom-ccsd'],
                                             'states': [{'number': 4}, {'number': 2, 'symmetry': 3}]})
    spec.validate()
    text = spec.molpro_input()
    # the number of states of symmetry 1 includes the reference state
    assert 'set,symmetry=[1,1,1,1,3,3]\n{hf}\n{ccsd\neom}\n' in text
    reread = InputSpecification(text)
    assert reread['states'] == spec['states'] and reread['method'] == ['hf', 'ccsd']
    assert 'variables' not in reread
    assert reread.molpro_input() == text
    spec['states'] = [{'symmetry': 1}, {'symmetry': 2}]
    assert 'set,symmetry=[1,2]\n' in spec.molpro_input()
    # two states means the ground state and one excitation
    spec['states'] = [{'number': 2}]
    assert 'set,symmetry=[1,1]\n' in spec.molpro_input()
    spec['states'] = [{'number': 1}]  # the ground state only: nothing is specified, and Molpro uses its defaults
    assert spec.molpro_input().endswith('{hf}\n{ccsd\neom}\n')


def test_eom_ccsd_program_specific(methods):
    methods.append('MULTI')
    # program-specific directives are still recognised
    text = 'geometry={n;n,n,1.4}\n{hf}\n{ccsd\neom,-4.1,-2.3}\n'
    spec = InputSpecification(text)
    assert spec['method'] == ['hf', 'ccsd']
    assert spec['states'] == [{'number': 4}, {'number': 2, 'symmetry': 3}]
    # and written if the states cannot be given with variables, here because another step also uses them
    spec['method'] = ['hf', 'eom-ccsd', 'multi']
    assert '{ccsd\neom,-4.1,-2.3}' in spec.molpro_input()
    spec['method'] = ['hf', 'eom-ccsd']
    spec['states'] = [{'symmetry': 1}, {'symmetry': 2}]
    assert 'set,symmetry=[1,2]\n' in spec.molpro_input()


def test_eom_ccsd_unrepresentable_left_alone(methods):
    for eom in ['eom,-3.1,2.2', 'eom,-3.1,trans=1', 'eom,2.1']:
        spec = InputSpecification('geometry={he}\n{hf}\n{ccsd\n' + eom + '}\n')
        assert 'states' not in spec and spec['method'][-1] == 'ccsd\n' + eom


def test_eom_ccsd_incomplete_states(methods):
    # no attempt is made to second-guess Molpro: missing or unusable states are simply not written
    for states in [None, {'number': 1}, {'charge': 1}, {'weight': [1]}]:
        spec = InputSpecification(specification={'geometry': 'He', 'method': ['hf', 'eom-ccsd']})
        if states is not None: spec['states'] = states
        assert spec.molpro_input().endswith('{hf}\n{ccsd\neom}\n')
    spec['states'] = [{'number': 1}, {'spin': 2}]  # passed on for Molpro to complain about
    assert 'set,spin=[0,2]' in spec.molpro_input()


def test_tddft(methods):
    methods.append('TDDFT')
    # singlets and triplets together cannot use variables, so need two steps with program-specific options
    spec = InputSpecification(specification={'geometry': 'F\nH F 0.92', 'method': ['ks,b3lyp', 'tddft,diagnost=1'],
                                             'states': [{'number': 3}, {'number': 6, 'symmetry': 3},
                                                        {'number': 1, 'spin': 2, 'symmetry': 2}]})
    spec.validate()
    text = spec.molpro_input()
    assert '{tddft,states=[-2.1,-6.3],diagnost=1}\n{tddft,states=[-1.2],diagnost=1,triplet=1}' in text
    reread = InputSpecification(text)
    assert reread['states'] == [{'number': 3}, {'number': 6, 'symmetry': 3}, {'symmetry': 2, 'spin': 2}]
    assert reread['method'] == ['ks,b3lyp', 'tddft,diagnost=1']
    assert reread.molpro_input() == text


def test_tddft_variables(methods):
    methods.append('TDDFT')
    spec = InputSpecification(specification={'geometry': 'F\nH F 0.92', 'method': ['ks,b3lyp', 'tddft,diagnost=1'],
                                             'states': [{'number': 3}, {'symmetry': 3}]})
    text = spec.molpro_input()
    assert 'set,symmetry=[1,1,1,3]\n{ks,b3lyp}\n{tddft,diagnost=1}\n' in text
    reread = InputSpecification(text)
    assert reread['states'] == spec['states'] and 'variables' not in reread and 'spin' not in reread
    assert reread.molpro_input() == text
    spec['states'] = [{'symmetry': 1}, {'spin': 2}, {'symmetry': 2, 'spin': 2}]  # triplets
    text = spec.molpro_input()
    assert 'set,spin=[0,2,2]\nset,symmetry=[1,1,2]\n' in text and 'triplet' not in text
    assert InputSpecification(text)['states'] == spec['states']
    # explicit options take priority over variables
    reread = InputSpecification('geometry={F;H,F,0.92}\nset,symmetry=[1,2]\n{ks,lda}\n{tddft,states=[-2.1]}\n')
    assert reread['states'] == [{'number': 3}] and 'variables' not in reread


def test_response_methods_read_without_being_supported(methods):
    # tddft, cc2 and eom-ccsd are not in the registry, but must still be read as method steps
    assert not {'tddft', 'cc2', 'eom-ccsd'} & {m.lower() for m in methods}
    for method, states in [(['rks,lda'], [{'number': 2}]),
                           (['rks,lda'], [{'number': 3}, {'symmetry': 2}]),
                           (['hf', 'cc2'], [{'number': 2}]),
                           (['hf', 'ccsd'], [{'number': 2}])]:
        spec = InputSpecification(specification={'geometry': 'F\nH F 0.92', 'method': method, 'states': states})
        text = spec.molpro_input()
        reread = InputSpecification(text)
        assert reread['states'] == states, text
        assert 'epilogue' not in reread and 'variables' not in reread, text
        assert reread.molpro_input() == text
    # the form that iMolpro writes
    reread = InputSpecification('geometry={he}\nset,symmetry=[1,1,1]\n{df-rks,lda}\n{df-tddft}\n')
    assert reread['states'] == [{'number': 3}] and reread['method'] == ['rks,lda']
    assert reread.get('density_fitting') and 'epilogue' not in reread


def test_spaces(methods):
    spec = InputSpecification(specification={'geometry': 'F\nH F 0.92', 'method': ['hf'],
                                             'spaces': {'frozen': [3, 1, 2], 'occ': [4, 1, 1, 0]}})
    spec.validate()
    text = spec.molpro_input()
    assert 'set,frozen=[3,1,2]\nset,occ=[4,1,1,0]\n' in text
    reread = InputSpecification(text)
    assert reread['spaces'] == {'frozen': [3, 1, 2], 'occ': [4, 1, 1, 0]}
    assert 'variables' not in reread
    assert reread.molpro_input() == text
    # case is ignored on reading, and other variables are left alone
    reread = InputSpecification('geometry={he}\nset,CLOSED=[1]\nset,core=[1, 0]\nset,foo=[1]\n{hf}\n')
    assert reread['spaces'] == {'closed': [1], 'core': [1, 0]} and reread['variables'] == {'foo': '[1]'}
    # a core space supersedes core_correlation, which is removed, and not written
    reread = InputSpecification('geometry={he}\ncore,small\nset,core=[1]\n{hf}\n')
    assert reread['spaces'] == {'core': [1]} and 'core_correlation' not in reread
    reread['core_correlation'] = 'large'
    assert 'core,large' not in reread.molpro_input() and 'set,core=[1]' in reread.molpro_input()
    assert InputSpecification('geometry={he}\ncore,small\nset,occ=[1]\n{hf}\n')['core_correlation'] == 'small'
    # something that is not a list of integers is not a space
    assert 'spaces' not in InputSpecification('geometry={he}\nset,frozen=x\n{hf}\n')
    # unknown spaces and too many symmetries are invalid
    for bad in [{'bogus': [1]}, {'frozen': [1] * 9}, {'frozen': [-1]}]:
        with pytest.raises(Exception):
            InputSpecification(specification={'geometry': 'he', 'spaces': bad}).validate()


def test_states_written_explicitly_are_equivalent(methods):
    # the input is equivalent to its specification whether the states are written with variables or with options
    for text, states in [
        ('geometry={o;h,o,2;h,o,2,h,104}\nbasis=cc-pV(D+d)Z-PP\n{df-rhf}\n{df-cc2,states=[4.1]}\n', [{'number': 5}]),
        ('geometry={he}\n{hf}\n{ccsd\neom,-2.1}\n', [{'number': 2}]),
        ('geometry={Ne}\n{uks,pbe0}\n{tddft,states=[-1.1,-1.2]}\n', [{'number': 2}, {'symmetry': 2}]),
    ]:
        spec = InputSpecification(text)
        assert spec['states'] == states
        assert spec.molpro_input() != text  # written with variables
        assert equivalent(text, spec) and equivalent(spec, text)
        assert not equivalent(text + '{ccsd}\n', spec)
    # a state specification that is not equivalent
    spec = InputSpecification('geometry={he}\n{hf}\n{ccsd\neom,-2.1}\n')
    assert not equivalent('geometry={he}\n{hf}\n{ccsd\neom,-3.1}\n', spec)


def test_simple_variables_give_no_states(methods):
    methods.extend(['MULTI', 'CASSCF'])
    for text, expected in [('set,spin=[2]\n', {'spin': 2}), ('set,spin=[2]\nset,symmetry=[1]\n', {'spin': 2}),
                           ('set,symmetry=[1]\nset,state=[1]\n', {}), ('set,charge=1\nset,spin=[1]\n', {'charge': 1, 'spin': 1})]:
        spec = InputSpecification('geometry={he}\n' + text + '{hf}\n{multi}\n')
        assert 'states' not in spec and 'variables' not in spec
        assert {k: spec[k] for k in ['spin', 'charge'] if k in spec} == expected


def test_cc2_variables(methods):
    methods.append('CC2')
    spec = InputSpecification(specification={'geometry': 'F\nH F 0.92', 'method': ['hf', 'df-cc2'],
                                             'states': [{'number': 3}, {'symmetry': 3}]})
    text = spec.molpro_input()
    assert 'set,symmetry=[1,1,1,3]\n' in text
    reread = InputSpecification(text)
    assert reread['states'] == spec['states'] and 'variables' not in reread
    spec['states'] = [{'symmetry': 1}, {'spin': 2}, {'symmetry': 2, 'spin': 2}]  # triplets
    text = spec.molpro_input()
    assert 'set,spin=[0,2,2]\nset,symmetry=[1,1,2]\n' in text
    assert InputSpecification(text)['states'] == spec['states']
    # explicit options take priority over variables
    reread = InputSpecification('geometry={he}\nset,symmetry=[1,2]\n{hf}\n{df-cc2,states=[-2.1]}\n')
    assert 'states' not in reread
    # singlets and triplets together need two steps with program-specific options
    spec['states'] = [{'number': 3}, {'symmetry': 3}, {'number': 2, 'spin': 2}]
    text = spec.molpro_input()
    assert '{df-cc2,states=[2.1,1.3]}\n{df-cc2,states=[2.1],triplet}\n' in text and 'set,' not in text
    reread = InputSpecification(text)
    assert reread['states'] == spec['states'] and reread['method'] == ['hf', 'cc2']
    assert reread.molpro_input() == InputSpecification(specification=dict(reread)).molpro_input()
    spec['states'] = {'number': 1}  # the ground state only
    assert 'cc2' in spec.molpro_input() and 'states=' not in spec.molpro_input() and 'set,' not in spec.molpro_input()


def test_tddft_unrepresentable_left_alone(methods):
    methods.append('TDDFT')
    for step in ['tddft,states=[2.1]', 'tddft,states=[-2.1],states=[-1.2]', 'tddft']:
        spec = InputSpecification('geometry={he}\n{ks,b3lyp}\n{' + step + '}\n')
        assert 'states' not in spec and spec['method'][-1] == step


def test_tddft_incomplete_states(methods):
    # charge and weight are ignored, and an unusual spin is passed on for Molpro to complain about
    for state in [{'charge': 1}, {'weight': [1]}, {'number': 1}]:
        spec = InputSpecification(specification={'geometry': 'He', 'method': ['ks,b3lyp', 'tddft'], 'states': state})
        assert spec.molpro_input().endswith('{ks,b3lyp}\n{tddft}\n')
    spec['states'] = [{'number': 1}, {'spin': 1}]
    assert 'set,spin=[0,1]' in spec.molpro_input()


def test_simple_state_without_states_method():
    spec = InputSpecification(specification={'geometry': 'He', 'method': 'hf', 'states': [{'charge': 1, 'spin': 1}]})
    assert 'set,charge=1\nset,spin=1\n{hf}' in spec.molpro_input()
    spec['states'] = {'charge': 1, 'symmetry': 2}  # not a simple state, and nothing to use it
    assert 'charge' not in spec.molpro_input()


def test_tddft_functional(methods):
    methods.append('TDDFT')
    for method, reference in [('tddft,pw91', 'ks,pw91'), ('utddft,pw91', 'uks,pw91')]:
        spec = InputSpecification(specification={'geometry': 'F\nH F 0.92', 'method': method})
        assert spec['method'] == [reference, 'tddft']
        assert spec.molpro_input() == 'geometry={F\nH F 0.92}\n{' + reference + '}\n{tddft}\n'
    spec = InputSpecification(specification={'geometry': 'F\nH F 0.92', 'method': ['utddft,pw91,diagnost=1'],
                                             'states': {'number': 3}})
    assert '{uks,pw91}\n{tddft,diagnost=1}\n' in spec.molpro_input() and 'set,symmetry=[1,1,1]' in spec.molpro_input()
    # no functional: still a ks or uks step, unless an orbital step has already appeared
    assert InputSpecification(specification={'geometry': 'He', 'method': 'tddft'})['method'] == ['ks', 'tddft']
    assert InputSpecification(specification={'geometry': 'He', 'method': ['utddft']})['method'] == ['uks', 'tddft']
    assert InputSpecification(specification={'geometry': 'He', 'method': 'tddft,diagnost=1'})['method'] == [
        'ks', 'tddft,diagnost=1']
    for step in ['tddft', 'tddft,states=[-2.1]', 'tddft,diagnost=1']:
        assert InputSpecification(specification={'geometry': 'He', 'method': ['ks,b3lyp', step]})['method'][-1] == step
        assert InputSpecification(specification={'geometry': 'He', 'method': ['hf', step]})['method'] == ['hf', step]


def test_tddft_implied_by_ks_and_states(methods):
    methods.append('TDDFT')
    spec = InputSpecification(specification={'geometry': 'Ne', 'method': 'ks,pbe0',
                                             'states': [{'symmetry': 1}, {'symmetry': 5}]})
    text = spec.molpro_input()
    assert text == 'geometry={Ne}\nset,symmetry=[1,5]\n{ks,pbe0}\n{tddft}\n'
    reread = InputSpecification(text)
    assert reread['method'] == ['ks,pbe0'] and reread['states'] == [{'symmetry': 1}, {'symmetry': 5}]
    assert reread.molpro_input() == text
    # the same from the short form of the input
    assert InputSpecification('geometry={Ne}\nsymmetry=[1,5]\n{ks,pbe0}\n{tddft}\n')['method'] == ['ks,pbe0']
    # uks, and triplets
    spec = InputSpecification(specification={'geometry': 'Ne', 'method': 'uks,pbe0',
                                             'states': [{'symmetry': 1}, {'spin': 2}]})
    assert spec.molpro_input() == 'geometry={Ne}\nset,spin=[0,2]\nset,symmetry=[1,1]\n{uks,pbe0}\n{tddft}\n'
    # no excited states, so no tddft step; and a tddft step with options is kept
    spec = InputSpecification(specification={'geometry': 'Ne', 'method': 'ks,pbe0', 'states': [{'symmetry': 1}]})
    assert spec.molpro_input() == 'geometry={Ne}\n{ks,pbe0}\n'
    reread = InputSpecification('geometry={Ne}\nsymmetry=[1,5]\n{ks,pbe0}\n{tddft,diagnost=1}\n')
    assert reread['method'] == ['ks,pbe0', 'tddft,diagnost=1'] and reread['states'] == [{'symmetry': 1}, {'symmetry': 5}]

def test_tddft_expected_from_input(methods):
    methods.append('TDDFT')
    given = {'geometry': 'Ne', 'hamiltonian': 'AE'}
    for input, spec in {
        'geometry={Ne}\nset,symmetry=[1,5]\n{ks,pbe0}\n{tddft}\n': {'method': ['ks,pbe0'],
                                                                    'states': [{'symmetry': 1}, {'symmetry': 5}]},
        'geometry={Ne}\nset,spin=[0,2]\nset,symmetry=[1,1]\n{uks,pbe0}\n{tddft}\n': {'method': ['uks,pbe0'],
                                                                                     'states': [{'symmetry': 1},
                                                                                                {'spin': 2}]},
        'geometry={Ne}\nset,symmetry=[5,1,1,1,5],charge=1\n{ks,pbe0}\n{tddft}\n': {'method': ['ks,pbe0'], 'charge': 1,
                                                                                   'states': [
                                                                                       {'symmetry': 5, 'number': 2},
                                                                                       {'number': 3}]},
        'geometry={Ne}\n{ks,pbe0;wf,charge=1,symmetry=5}\n{tddft,states=[-3.5,-1.1]}\n': {'method': ['ks,pbe0'], 'charge': 1,
                                                                                          'states': [
                                                                                              {'symmetry': 5, 'number': 2},
                                                                                              {'number': 3}]},
    }.items():
        assert InputSpecification(input).without_defaults == InputSpecification(specification={**given, **spec}).without_defaults

def test_tddft_expected_from_spec(methods):
    methods.append('TDDFT')
    given = {'geometry': 'Ne'}
    for input, spec in {
        'geometry={Ne}\nset,symmetry=[1,5]\n{ks,pbe0}\n{tddft}\n': {'method': ['ks,pbe0'],
                                                                    'states': [{'symmetry': 1}, {'symmetry': 5}]},
        'geometry={Ne}\nset,spin=[0,2]\nset,symmetry=[1,1]\n{uks,pbe0}\n{tddft}\n': {'method': ['uks,pbe0'],
                                                                                     'states': [{'symmetry': 1},
                                                                                                {'spin': 2}]},
        'geometry={Ne}\nset,charge=1\nset,symmetry=[5,5,1,1,1]\n{ks,pbe0}\n{tddft}\n': {'method': ['ks,pbe0'], 'charge': 1,
                                                                                   'states': [
                                                                                       {'symmetry': 5, 'number': 2},
                                                                                       {'number': 3}]},
    }.items():
        assert InputSpecification(specification={**given, **spec}).molpro_input() == input



def test_eom_and_cc2_implied_by_states(methods):
    methods.append('CC2')
    # a final ccsd step with excited states means EOM-CCSD
    spec = InputSpecification(specification={'geometry': 'F\nH F 0.92', 'method': ['hf', 'ccsd'],
                                             'states': [{'symmetry': 1}, {'symmetry': 3}]})
    text = spec.molpro_input()
    assert text.endswith('set,symmetry=[1,3]\n{hf}\n{ccsd\neom}\n')
    reread = InputSpecification(text)
    assert reread['method'] == ['hf', 'ccsd'] and reread['states'] == [{'symmetry': 1}, {'symmetry': 3}]
    assert reread.molpro_input() == text
    # ground state only, or a perturbative triples step: plain coupled cluster
    spec['states'] = [{'symmetry': 1}]
    assert spec.molpro_input().endswith('{hf}\n{ccsd}\n')
    spec['method'] = ['hf', 'ccsd(t)']
    spec['states'] = [{'number': 2}]
    assert spec.molpro_input().endswith('{hf}\n{ccsd(t)}\n')
    # cc2 needs nothing added, whether or not density fitting is given
    for method in ['cc2', 'df-cc2']:
        spec = InputSpecification(specification={'geometry': 'F\nH F 0.92', 'method': ['hf', method],
                                                 'states': [{'symmetry': 1}, {'symmetry': 3}]})
        assert 'set,symmetry=[1,3]\n' in spec.molpro_input() and spec.molpro_input().endswith('cc2}\n')


def test_reference_symmetry_and_charge(methods):
    methods.append('TDDFT')
    # the first state is the reference, here of symmetry 2; states of the same symmetry are combined
    expected = {'method': ['uks,pbe0'], 'charge': 1, 'states': [{'symmetry': 2, 'number': 2}, {'symmetry': 1}]}
    text = 'geometry={Ne}\nset,charge=1\nset,symmetry=[2,2,1]\n{uks,pbe0}\n{tddft}\n'
    for source in ['geometry={Ne};set,charge=1;set,symmetry=[2,1,2];uks,pbe0;tddft',
                   'geometry={Ne};{uks,pbe0;wf,charge=1,symmetry=2};tddft,states=[-1.2,-1.1]']:
        spec = InputSpecification(source)
        assert {k: spec[k] for k in expected} == expected and 'variables' not in spec
        assert spec.molpro_input() == text
    # and for coupled cluster, where an excitation of irrep k has the state symmetry of the product
    spec = InputSpecification(specification={'geometry': 'Ne', 'method': 'ks,pbe0', 'states': expected['states']})
    assert 'set,symmetry=[2,2,1]\n' in spec.molpro_input()


def test_number_of_symmetries():
    from pymolpro.molpro_input import number_of_symmetries
    assert [number_of_symmetries(g) for g in ['C1', 'Cs', 'Ci', 'C2', 'C2v', 'C2h', 'D2', 'D2h']] == [1, 2, 2, 2, 4, 4, 4, 8]
    assert number_of_symmetries('c2V') == 4
    assert number_of_symmetries('Td') is None and number_of_symmetries(None) is None


def test_density_fitted_hf_and_ks_are_not_doubled(methods):
    for text, method in [('{df-hf}', ['hf']), ('{DF-HF}', ['hf']), ('{df-rhf}', ['rhf']), ('{df-ks,pbe}', ['ks,pbe']),
                         ('{df-hf}\n{df-cc2}', ['hf', 'cc2']), ('{df-hf}\n{df-ccsd}', ['hf', 'ccsd'])]:
        spec = InputSpecification('geometry={he}\nbasis=cc-pvdz\n' + text + '\n')
        assert spec['method'] == method and spec['density_fitting'], text
        assert 'df-df-' not in spec.molpro_input() and 'df-' in spec.molpro_input(), text
        reread = InputSpecification(spec.molpro_input())
        assert reread['method'] == method and reread.molpro_input() == spec.molpro_input(), text


def test_gridacc(methods):
    spec = InputSpecification('geometry={he}\nbasis=cc-pvdz\n{rks,pbe}\n')
    assert spec.gridacc == 'medium' and spec.density_functional == 'PBE' and 'gridacc' not in spec
    spec.gridacc = 'high'
    assert spec['gridacc'] == 'high' and spec['method'] in ('rks,pbe', ['rks,pbe'])
    text = spec.molpro_input()
    assert text.endswith('{grid,gridacc=high}\n{rks,pbe}\n')
    assert spec.gridacc == 'high' and spec.density_functional == 'PBE'
    spec.validate()
    reread = InputSpecification(text)
    assert reread.gridacc == 'high' and reread['gridacc'] == 'high' and equivalent(text, reread)
    assert reread.molpro_input() == text
    spec.gridacc = 'veryhigh'  # replaces
    assert spec.molpro_input().count('gridacc') == 1 and spec.gridacc == 'veryhigh'
    spec.gridacc = 'medium'  # the default is not written
    assert 'gridacc' not in spec.molpro_input() and 'gridacc' not in spec and spec.gridacc == 'medium'
    # the same grid for ground and excited states, with density fitting
    text = 'geometry={he}\nbasis=cc-pvdz\n{grid,gridacc=veryhigh}\n{df-rks,pbe0}\n{df-tddft}\n'
    spec = InputSpecification(text)
    assert spec['gridacc'] == 'veryhigh' and spec.gridacc == 'veryhigh' and spec['density_fitting']
    assert spec['method'] == ['rks,pbe0', 'tddft'] and equivalent(text, spec)
    spec.gridacc = 'low'
    assert spec.molpro_input().endswith('{grid,gridacc=low}\n{df-rks,pbe0}\n{df-tddft}\n')
    # with states, the grid comes before the set commands, and such input is equivalent to its specification
    text = 'geometry={he}\nbasis=cc-pvdz\n{grid,gridacc=high}\nset,symmetry=[1,1]\n{df-rks,pbe0}\n{df-tddft}\n'
    spec = InputSpecification(text)
    assert spec['gridacc'] == 'high' and spec['states'] == [{'number': 2}] and spec['method'] == ['rks,pbe0']
    assert spec.molpro_input() == text and equivalent(text, spec)
    spec = InputSpecification('geometry={he}\nbasis=cc-pvdz\n{grid,gridacc=high}\nset,symmetry=[1,1];df-rks,pbe0;df-tddft')
    assert spec.molpro_input() == text and equivalent(text, spec)
    # no functional given: the option is not mistaken for one
    spec = InputSpecification('geometry={he}\nbasis=cc-pvdz\n{uks,gridacc=low}\n')
    assert spec.gridacc == 'low' and spec.density_functional == 'LDA'
    # a gridacc option on the Kohn-Sham command is still read, and replaced by the global setting
    spec.gridacc = 'high'
    assert spec.molpro_input().endswith('{grid,gridacc=high}\n{uks}\n')
    # not a Kohn-Sham calculation
    spec = InputSpecification('geometry={he}\nbasis=cc-pvdz\n{rhf}\n')
    assert spec.gridacc is None
    spec.gridacc = 'high'
    assert 'gridacc' not in spec.molpro_input()
    # other grid options are not understood, so the input does not round-trip
    text = 'geometry={he}\nbasis=cc-pvdz\n{grid,gridacc=high,other=1}\n{rks,pbe}\n'
    assert not equivalent(text, InputSpecification(text))


def test_multireference_steps(methods):
    spec = InputSpecification()
    spec['geometry'] = '{O;H,O,1;H,O,1,H,104}'
    spec['method'] = ['HF', 'MRCI']
    spec['states'] = [{'symmetry': 1, 'number': 2}, {'symmetry': 2, 'spin': 2}]
    spec['spaces'] = {'mcclosed': [1], 'mcocc': [4, 1, 2], 'occ': [5, 1, 2]}
    text = spec.molpro_input()
    assert 'set,mcclosed=[1]\nset,mcocc=[4,1,2]' in text or 'set,mcocc=[4,1,2]' in text
    assert 'set,occ=[5,1,2]' in text
    assert '{HF}\n{mcscf}\n' in text
    assert '{MRCI\nwf,charge=0,symmetry=1,spin=0\nstate,2}' in text
    assert '{MRCI\nwf,charge=0,symmetry=2,spin=2\nstate,1}' in text


def test_multireference_default_state(methods):
    spec = InputSpecification()
    spec['geometry'] = '{O;H,O,1;H,O,1,H,104}'
    spec['method'] = ['HF', 'MRCI']
    text = spec.molpro_input()
    assert '{HF}\n{mcscf}\n{MRCI}' in text
    assert 'wf,' not in text and 'state,' not in text


def test_multireference_roundtrip(methods):
    for states in [None, [{'symmetry': 1, 'number': 2}, {'symmetry': 2, 'spin': 2}]]:
        spec = InputSpecification()
        spec['geometry'] = '{O;H,O,1;H,O,1,H,104}'
        spec['method'] = ['mrci']
        if states:
            spec['states'] = states
        text = spec.molpro_input()
        parsed = InputSpecification(text)
        assert parsed['method'] == ['mrci'], parsed['method']
        assert InputSpecification(parsed.molpro_input()) == parsed


def test_reference_is_implied_by_post_hartree_fock_method(methods):
    text = 'geometry={he}\nbasis=cc-pvdz\n{rhf}\n{ccsd}\n'
    spec = InputSpecification(text)
    assert spec['method'] == ['ccsd']
    assert spec.method == 'ccsd'
    assert spec.molpro_input().endswith('{rhf}\n{ccsd}\n')
    assert InputSpecification(spec.molpro_input()) == spec
    # a reference that is not a bare rhf is kept
    assert InputSpecification('geometry={he}\nbasis=cc-pvdz\n{uhf}\n{ccsd}\n')['method'] == ['uhf', 'ccsd']
    assert InputSpecification('geometry={he}\nbasis=cc-pvdz\n{rhf,maxit=5}\n{ccsd}\n')['method'][0] == 'rhf,maxit=5'


def test_implied_job_steps(methods):
    text = 'geometry={he}\nbasis=cc-pvdz\n{df-rhf}\n{df-mcscf}\n{df-caspt2}\n'
    spec = InputSpecification(text)
    assert spec['method'] == ['caspt2']
    assert [step.command for step in spec.job_steps] == ['rhf', 'mcscf', 'caspt2']
    for index, option in enumerate(['maxit=5', 'maxit=6', 'maxit=7']):
        step = spec.job_steps[index]
        step.options = step.options + [option]
        spec.set_job_step(step, index)
    assert spec['method'] == ['rhf,maxit=5', 'mcscf,maxit=6', 'caspt2,maxit=7']
    assert [step.options for step in spec.job_steps] == [['maxit=5'], ['maxit=6'], ['maxit=7']]
    assert InputSpecification(spec.molpro_input())['method'] == spec['method']
    # a step that is given options is no longer implied, but the others still are
    spec = InputSpecification(text)
    step = spec.job_steps[1]
    step.options = ['maxit=6']
    spec.set_job_step(step, 1)
    assert spec['method'] == ['rhf', 'mcscf,maxit=6', 'caspt2']
    spec = InputSpecification(text)
    step = spec.job_steps[0]
    step.options = ['maxit=5']
    spec.set_job_step(step, 0)
    assert spec['method'] == ['rhf,maxit=5', 'caspt2']
    assert spec.molpro_input().count('mcscf') == 1


def test_cpmcscf_for_state_averaged_gradient(methods):
    text = ('geometry={o;h,o,2;h,o,2,h,104}\nbasis=vdz\nproc ansatz\n{rhf}\n{mcscf}\nendproc\nansatz\n'
            '{optg,proc=ansatz}\n')
    spec = InputSpecification(text)
    assert 'cpmcscf' not in spec.molpro_input()
    spec['states'] = [{'symmetry': 1, 'number': 2}, {'symmetry': 2, 'number': 3}]
    generated = spec.molpro_input()
    assert '{mcscf\ncpmcscf,grad,3.2}\nendproc' in generated
    reread = InputSpecification(generated)
    assert 'epilogue' not in reread and reread['method'] == ['rhf', 'mcscf']
    assert reread.molpro_input() == generated
    spec['states'] = [{'symmetry': 1}]
    assert 'cpmcscf' not in spec.molpro_input()


def test_cc2_exgrad_for_optimisation():
    def cc2_line(job_type, states, method=('hf', 'cc2')):
        spec = InputSpecification(specification={'geometry': 'F\nH F 0.92', 'method': list(method),
                                                 'job_type': job_type, 'states': states})
        return [line for line in spec.molpro_input().split('\n') if 'cc2' in line]

    assert cc2_line('OPT', [{'number': 3}]) == ['{cc2,exgrad=2.1}']  # the third state of symmetry 1 is the second excited
    assert cc2_line('OPT', [{'number': 2}, {'number': 2, 'symmetry': 2}]) == ['{cc2,exgrad=2.2}']  # not decremented
    assert cc2_line('OPT', [{'number': 1}]) == ['{cc2}']
    assert cc2_line('SP', [{'number': 3}]) == ['{cc2}']
    assert cc2_line('OPT', [{'number': 4}], ('hf', 'cc2,exgrad=2.1')) == ['{cc2,exgrad=3.1}']


def test_tddft_gradient_options_for_optimisation():
    def lines(job_type, states, method=('ks,pbe0',), density_fitting=False):
        spec = InputSpecification(specification={'geometry': 'F\nH F 0.92', 'method': list(method), 'job_type': job_type,
                                                 'states': states, 'density_fitting': density_fitting})
        return [line for line in spec.molpro_input().split('\n') if 'tddft' in line or 'optg' in line]

    assert lines('OPT', [{'number': 3}]) == ['{tddft,gradvec=2}', '{optg,savexyz=optimised.xyz,proc=ansatz}']
    assert lines('OPT', [{'number': 3}], density_fitting=True)[0] == '{df-tddft,gradvec=2}'
    assert lines('OPT', [{'number': 1}]) == ['{optg,savexyz=optimised.xyz,proc=ansatz}']
    assert lines('SP', [{'number': 3}]) == ['{tddft}']
    several = lines('OPT', [{'number': 2}, {'number': 2, 'symmetry': 2}])
    assert 'gradvec' not in ''.join(several) and any('optg' in l and 'numerical' in l for l in several)
