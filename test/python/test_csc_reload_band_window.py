#!/usr/bin/env python
# Between DFT steps of a VASP CSC run the converter rewrites dft_input, and the
# number of bands in the energy window can change. Here the converter output loses
# the top band at every k point; the SumkDFT object must pick up all band-window
# dependent fields, otherwise lattice_gf fails on mismatched shapes.

import os
import shutil
import tempfile
import unittest

import numpy as np
from h5 import HDFArchive
from triqs.gf import MeshImFreq
from triqs_dft_tools.sumk_dft import SumkDFT

from solid_dmft.csc_flow import _reload_band_window_input, BAND_WINDOW_DFT_INPUT

INPUT_H5 = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'svo_hubbardI_basic', 'inp.h5')


class TestCscReloadBandWindow(unittest.TestCase):

    def setUp(self):
        self.cwd = os.getcwd()
        self.tmpdir = tempfile.mkdtemp()
        os.chdir(self.tmpdir)
        shutil.copyfile(INPUT_H5, 'inp.h5')
        self.sum_k = SumkDFT(hdf_file='inp.h5', mesh=MeshImFreq(beta=10, statistic='Fermion', n_iw=64))

        with HDFArchive('inp.h5', 'a') as archive:
            dft_input = archive['dft_input']
            n_bands = dft_input['n_orbitals'].max()
            self.new = {'n_orbitals': dft_input['n_orbitals'] - 1,
                        'hopping': dft_input['hopping'][..., :n_bands-1, :n_bands-1],
                        'proj_mat': dft_input['proj_mat'][..., :n_bands-1],
                        'density_required': dft_input['density_required'] - 0.25,
                        'charge_below': dft_input['charge_below'] + 0.25}
            for key, value in self.new.items():
                dft_input[key] = value

    def tearDown(self):
        os.chdir(self.cwd)
        shutil.rmtree(self.tmpdir)

    def test_partial_reload_fails(self):
        self.sum_k.proj_mat = self.new['proj_mat']
        self.sum_k.hopping = self.new['hopping']
        with self.assertRaises(ValueError):
            self.sum_k.total_density(mu=0.0, with_Sigma=False, with_dc=False)

    def test_reload(self):
        _reload_band_window_input(self.sum_k)
        for key in BAND_WINDOW_DFT_INPUT:
            np.testing.assert_array_equal(getattr(self.sum_k, key), self.new[key], err_msg=key)
        density = self.sum_k.total_density(mu=0.0, with_Sigma=False, with_dc=False).real
        self.assertTrue(np.isfinite(density))

    def test_missing_field(self):
        with HDFArchive('missing.h5', 'w') as archive:
            archive.create_group('dft_input')
            for key, value in self.new.items():
                if key != 'charge_below':
                    archive['dft_input'][key] = value
        self.sum_k.hdf_file = 'missing.h5'
        with self.assertRaises(KeyError):
            _reload_band_window_input(self.sum_k)


if __name__ == '__main__':
    unittest.main()
