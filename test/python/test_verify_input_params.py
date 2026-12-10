#!/usr/bin/env python
# Input checks run by main.run_dmft on the config merged with default.toml.

import copy
import os
import tomllib
import unittest

import solid_dmft.io_tools
from solid_dmft.io_tools.postproc_toml_dict import merge_config_with_default
from solid_dmft.io_tools.verify_input_params import verify_before_dmft_cycle

with open(os.path.join(os.path.dirname(solid_dmft.io_tools.__file__), 'default.toml'), 'rb') as file:
    DEFAULT_PARAMS = tomllib.load(file)

IMAG_AXIS_CONFIG = {'general': {'seedname': 'test', 'h_int_type': 'kanamori', 'U': 4.0, 'J': 0.7,
                                'beta': 20.0, 'n_iter_dmft': 1},
                    'dft': {'dft_code': 'vasp'}}


def _full_params(config):
    return merge_config_with_default(copy.deepcopy(config), DEFAULT_PARAMS, {'solver': 'type'})


class TestVerifyInputParams(unittest.TestCase):

    def test_hubbardI_requires_eta(self):
        config = dict(IMAG_AXIS_CONFIG, solver={'type': 'hubbardI'})
        with self.assertRaisesRegex(ValueError, 'eta'):
            verify_before_dmft_cycle(_full_params(config))

    def test_hubbardI_with_eta(self):
        config = dict(IMAG_AXIS_CONFIG, solver={'type': 'hubbardI'})
        config['general'] = dict(config['general'], eta=0.1)
        verify_before_dmft_cycle(_full_params(config))

    def test_cthyb_without_eta(self):
        config = dict(IMAG_AXIS_CONFIG, solver={'type': 'cthyb', 'length_cycle': 100,
                                                'n_warmup_cycles': 1000, 'n_cycles_tot': 10000})
        verify_before_dmft_cycle(_full_params(config))


if __name__ == '__main__':
    unittest.main()
