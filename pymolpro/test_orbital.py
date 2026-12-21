import unittest

from ase.io.vasp_parsers.vasp_outcar_parsers import search_lines

import pymolpro
import math
import numpy as np
from lxml import etree
import pathlib


class TestOrbital(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = etree.Element("molpro")
        orbitals_node = etree.SubElement(cls.root, "orbitals", attrib={'sidecar': str(pathlib.Path(__file__).parent.parent / 'example.xml-sidecar')})
        orbital_node = etree.SubElement(orbitals_node, "orbital", occupation='2.0', ID='1.1',
                                        moments='0.0 0.0 0.0 1.0 2.0 3.0 1.0 0.7 -0.4 0.0')
        orbital_node.text = '1.0 2.0'
        cls.orbital = pymolpro.Orbital(orbital_node)
        orbital_node = etree.SubElement(orbitals_node, "orbital", occupation='2.0', ID='2.1',
                                        moments='0.0 0.0 0.0 1.0 1.0 1.0 0.0 0.0 0.0 0.0')
        orbital_node.text = '1.0 2.0'
        cls.aligned_orbital = pymolpro.Orbital(orbital_node)
        # <orbital occupation="2.0" energy="-0.592155" ID="1.1" symmetryID="1"
# moments="0.0 0.0 0.0 0.756290094524172 0.756290094524172 1.02438877380231 0.0 0.0 0.0 0.548208235906381" sidecar_offset="0">
# 0.686764493914786 -0.170271973364213 0.0 0.0 0.22485148746517E-01 0.686764493914786 -0.170271973364213 0.0 0.0 -0.22485148746517E-01
# </orbital>
        from_xml_node = etree.SubElement(orbitals_node, "orbital", occupation='2.0', ID='3.1',
        moments='0.0 0.0 0.0 0.756290094524172 0.756290094524172 1.02438877380231 0.0 0.0 0.0 0.548208235906381')
        from_xml_node.text = '0.686764493914786 -0.170271973364213 0.0 0.0 0.22485148746517E-01 0.686764493914786 -0.170271973364213 0.0 0.0 -0.22485148746517E-01'
        cls.orbital_from_xml = pymolpro.Orbital(from_xml_node)
        from_sidecar_node = etree.SubElement(orbitals_node, "orbital", occupation='2.0', ID='4.1', sidecar_offset='0',
        moments='0.0 0.0 0.0 0.756290094524172 0.756290094524172 1.02438877380231 0.0 0.0 0.0 0.548208235906381')
        cls.orbital_from_sidecar = pymolpro.Orbital(from_sidecar_node,'/')


    def test_construction(self):
        self.assertEqual(self.orbital.ID, '1.1')  # add assertion here
        self.assertEqual(self.orbital.occupation, 2.0)  # add assertion here
        np.testing.assert_array_equal(self.orbital.coefficients, np.array([1.0, 2.0]))

    def test_sidecar(self):
        # print(self.orbital_from_sidecar.coefficients)
        # print(self.orbital_from_xml.coefficients)
        # print(np.array(self.orbital_from_xml.coefficients))
        # self.assertAlmostEqual(self.orbital_from_sidecar.coefficients[0], self.orbital_from_xml.coefficients[0])
        np.testing.assert_array_almost_equal(np.array(self.orbital_from_sidecar.coefficients), self.orbital_from_xml.coefficients)
        try:
            np.testing.assert_array_equal(np.array(self.orbital_from_sidecar.coefficients), self.orbital_from_xml.coefficients)
        except:
            return
        raise "Should have raised an exception"

    def test_axes(self):
        self.assertEqual(self.orbital.ID, '1.1')
        reconstructed_second_moments = np.matmul(self.orbital.axes,
                                                 np.matmul(np.diagflat(self.orbital.second_moment_eigenvalues),
                                                           self.orbital.axes.transpose()))
        np.testing.assert_almost_equal(reconstructed_second_moments, self.orbital.local_second_moments)

    def test_large_grid(self):
        for grid in ['Gauss-Hermite', 'Lebedev-Mura', 'Lebedev-Gauss-Laguerre']:
            points = self.aligned_orbital.grid(47, grid,
                                               scale=2.0 if 'Mura' in grid else 0.5 if 'Hermite' in grid else 1.0)
            integral = 0.0
            for i in range(len(points)):
                # integral += weights[i] * math.exp(-np.linalg.norm(points[i, :])) / 4 / math.pi
                integral += points[i, 3] * math.exp(-pow(np.linalg.norm(points[i, :3]), 2)) / pow(math.pi, 1.5)
            self.assertAlmostEqual(integral, 1.0, 11, msg=grid)

    def test_gauss_hermite(self):
        from scipy.special import factorial2
        size = 15
        points = self.aligned_orbital.grid(size, 'Gauss-Hermite', scale=1.0)
        integrals = []
        for power in range(0, size // 2):
            f2 = factorial2(2 * power - 1) if power > 0 else 1  # circumvent bug in scipy 1.11.1
            integral002 = 0.0
            integral022 = 0.0
            for p in points:
                x2 = pow(p[0], 2)
                y2 = pow(p[1], 2)
                z2 = pow(p[2], 2)
                r2 = x2 + y2 + z2
                integral002 += p[3] * pow(z2, power) * math.exp(-r2 / 2)
                integral022 += p[3] * pow(y2 * z2, power) * math.exp(-r2 / 2)
            integrals.append(integral002 / f2 / pow(2 * math.pi, 1.5))
            integrals.append(integral022 / pow(f2, 2) / pow(2 * math.pi, 1.5))
        for integral in integrals:
            self.assertAlmostEqual(integral, 1, 13, msg=integrals)

    def test_mura(self):
        integrals = []
        for size in range(1, 10):
            for m in range(1, 5):
                points = self.aligned_orbital.grid(size, 'Lebedev-Mura', scale=1.0, grid_parameters=[m, 1])
                alpha = 0.7475238520470884
                alpha = 1
                integral = 0.0
                integralx = 0.0
                for p in points:
                    x2 = pow(p[0], 2)
                    y2 = pow(p[1], 2)
                    z2 = pow(p[2], 2)
                    r2 = x2 + y2 + z2
                    r = math.sqrt(r2)
                    x = pow(1 - math.exp(-r / alpha), 1.0 / float(m))
                    integrand = math.exp(-r) / r2 / 4 / math.pi / (
                            pow(x, m - 1) * alpha * m)  # should integrate to 1 exactly on this grid
                    integral += p[3] * integrand
                    integralx += 2 * x * p[3] * integrand
                integrals.append(integral)
                integrals.append(integralx)
        for integral in integrals:
            self.assertAlmostEqual(integral, 1, 12, msg=integrals)

    def test_mura_exponential(self):
        beta = 2 * math.sqrt(3.0)
        size = 20
        alpha = 1 / beta
        alpha = 1
        scales = []
        errors = []
        smerrors = []
        ldaerrors = []
        coulomberrors = []
        for scalelog in range(-10, 10):
            scale = math.exp(scalelog / 100.0)
            alpha = scale / beta
            for m in range(2, 5):
                points = self.aligned_orbital.grid(size, 'Lebedev-Mura', scale=alpha, grid_parameters=[m])
                # print("alpha=",alpha)
                # print(points)
                norm = 0
                sm = 0
                lda = 0
                coulomb = 0
                for p in points:
                    r = np.linalg.norm(p[:3])
                    norm += p[3] * (pow(beta, 3) / 8 / math.pi) * math.exp(-beta * r)
                    lda += p[3] * pow((pow(beta, 3) / 8 / math.pi) * math.exp(-beta * r), 4.0 / 3.0)
                    coulomb += p[3] / r * (pow(beta, 3) / 8 / math.pi) * math.exp(-beta * r)
                    sm += p[3] * r * r * (pow(beta, 3) / 8 / math.pi) * math.exp(-beta * r)
                # print(norm)
                scales.append(scale)
                errors.append(abs(norm - 1))
                ldaerrors.append(abs(lda - 27 * beta / 128.0 / pow(math.pi, 1.0 / 3.0)))
                coulomberrors.append(abs(coulomb - beta / 2))
                smerrors.append(abs(sm - 1))
                self.assertLessEqual(smerrors[-1], 1e-4)
                self.assertLessEqual(errors[-1], 2e-6)
                self.assertLessEqual(ldaerrors[-1], 1e-7)
                self.assertLessEqual(coulomberrors[-1], 1e-4)
        if False:
            import matplotlib.pyplot as plt
            plt.loglog(scales, errors)
            plt.loglog(scales, smerrors)
            plt.loglog(scales, ldaerrors)
            plt.loglog(scales, coulomberrors)
            plt.legend(['norm', 'second moment', 'lda', 'coulomb'])
            plt.show()

    def test_evaluateOrbitals(self):
        if pymolpro.local_molpro_root():
            p = pymolpro.Project("evaluate_charge_density")
            p.write_input('''
            basis,cc-pVDZ
            geometry={f;h,f,1.732}
            set,sewprop=0
            gexpec,delta,f
            gexpec,delta,h
            rhf
            {casscf;closed,2;state,3;natorb,2251.2,state=1.1};!put,xml
            {casscf;closed,2;state,3;natorb,2252.2,state=2.1};!put,xml
            {casscf;closed,2;state,3;natorb,2253.2,state=3.1};!put,xml
            ''')
            # p.write_input('basis,vdz(p);set,sewprop=0;geometry={Ne;He,Ne,10};gexpec,delta,Ne;gexpec,delta,He;rhf;ks')
            p.run(wait=True)
            assert p.status == 'completed'
            atoms = p.geometry()
            points = [atom['xyz'] for atom in atoms]

            results = []
            for state in range(0,len(p.xpath('//orbitals'))+0):
                orbitalsAtPoints = p.evaluateOrbitals(points, instance=state)
                results.append([0.0 for point in points])
                for orbital in orbitalsAtPoints:
                    for ipoint in range(len(orbital['values'])):
                        results[-1][ipoint] += orbital['values'][ipoint] ** 2 * orbital['occ']

                for atom in atoms:
                    search_ = '(//property[@name="DELTA(' + atom['elementType'].upper() + ')"])[' + str(state + 1) + ']'
                    # print('search_', search_, 'value', p.xpath_search(search_, 'value'))
                    value = float(p.xpath_search(search_, 'value')[0])
                    # print(state + 1, atom['elementType'], value)
                    # print(state + 1, atom['elementType'], results[state][atoms.index(atom)], value,
                    #       results[state][atoms.index(atom)] - value)

                    self.assertAlmostEqual(results[state][atoms.index(atom)], value, 4,
                                           'Atom ' + atom['elementType'] + ', state ' + str(state + 1))


if __name__ == '__main__':
    unittest.main()


class TestEvaluateOrbitalSets(unittest.TestCase):
    """UHF output has separate alpha and beta <orbitals> nodes in one molecule"""

    def setUp(self):
        ns = 'http://www.molpro.net/schema/molpro-output'
        self.molecule = etree.Element('{%s}molecule' % ns)
        for spin, coefficients in (('alpha', '1.0 0.0'), ('beta', '0.0 2.0')):
            orbitals_node = etree.SubElement(self.molecule, '{%s}orbitals' % ns, spin=spin)
            orbital_node = etree.SubElement(orbitals_node, '{%s}orbital' % ns, occupation='1.0',
                                            ID='1.1' if spin == 'alpha' else '-1.1')
            orbital_node.text = coefficients
        self.points = np.zeros((3, 3))

    def evaluate(self, **kwargs):
        from unittest import mock
        with mock.patch('pymolpro.grid.evaluateBasis', return_value=np.ones((2, 3))):
            return pymolpro.grid.evaluateOrbitals(self.molecule, self.points, values=True, **kwargs)

    def test_multiple_sets_without_selection_fails(self):
        with self.assertRaises(Exception):
            self.evaluate(ID='1.1')

    def test_selected_set(self):
        alpha, beta = self.molecule[0], self.molecule[1]
        np.testing.assert_allclose(self.evaluate(ID='1.1', orbital_set=alpha), np.ones(3))
        np.testing.assert_allclose(self.evaluate(ID='-1.1', orbital_set=beta), 2 * np.ones(3))


class TestCartesianShells(unittest.TestCase):
    def test_component_counts_and_order(self):
        from pymolpro.grid import cartesian_powers, cartesian_normfac
        for l in range(10):
            powers = cartesian_powers(l)
            self.assertEqual(len(powers), (l + 1) * (l + 2) // 2)
            self.assertEqual(len(set(powers)), len(powers))
            self.assertTrue(all(sum(p) == l for p in powers))
        self.assertEqual(cartesian_powers(2), ((2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)))
        self.assertEqual(cartesian_powers(6)[:3], ((6, 0, 0), (5, 1, 0), (5, 0, 1)))

    def test_normfac(self):
        from pymolpro.grid import cartesian_normfac
        self.assertEqual(cartesian_normfac((4, 0, 0)), 105)
        self.assertEqual(cartesian_normfac((2, 1, 1)), 3)
        self.assertEqual(cartesian_normfac((9, 0, 0)), 34459425)
