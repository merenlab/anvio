#!/usr/bin/env python
# tests for reading split coverages back from an auxiliary data db with AuxiliaryDataForSplitCoverages.get_all

import os
import shutil
import tempfile
import numpy as np

import anvio.auxiliarydataops as auxiliarydataops

from anvio.errors import AuxiliaryDataError

split_names = {'split_A', 'split_B', 'split_C'}

temp_dir = tempfile.mkdtemp()
db_path = os.path.join(temp_dir, 'AUXILIARY-DATA.db')

try:
    aux = auxiliarydataops.AuxiliaryDataForSplitCoverages(db_path, 'hash', create_new=True, quiet=True)
    for split_name in split_names:
        aux.append(split_name, 'sample_1', np.array([1, 2, 3], dtype=np.uint16))
    aux.store()
    aux.close()

    aux = auxiliarydataops.AuxiliaryDataForSplitCoverages(db_path, 'hash', quiet=True)

    # no split names means all of them
    assert set(aux.get_all()) == split_names

    # a set of split names means only those
    assert set(aux.get_all({'split_A'})) == {'split_A'}
    assert set(aux.get_all({'split_A', 'split_C'})) == {'split_A', 'split_C'}
    assert aux.get_all(set()) == {}
    assert list(aux.get_all({'split_B'})['split_B']['sample_1']) == [1, 2, 3]

    try:
        aux.get_all(['split_A'])
        raise AssertionError('a list of split names should not be accepted')
    except AuxiliaryDataError:
        pass

    aux.close()
finally:
    shutil.rmtree(temp_dir)

print('All AuxiliaryDataForSplitCoverages.get_all tests passed.')
