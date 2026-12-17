import json
import os
import numpy as np
from SpinModelDM import SpinSystem


def test_numpy_int_keys_are_serialized_as_plain_strings(tmp_path):
    system = SpinSystem(width=4, height=4, Jx=1, Jy=1, Jz=1)
    data = {np.int64(3): 'value'}
    path = tmp_path / 'sample.json'
    with open(path, 'w') as fh:
        json.dump(data, fh)
    with open(path, 'r') as fh:
        loaded = json.load(fh)
    assert list(loaded.keys()) == ['3']
