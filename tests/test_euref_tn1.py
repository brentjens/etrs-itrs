r'''
Checks against the numerical examples in Appendix B of EUREF Technical
Note 1, version of 2024-March-04
(https://etrs89.ign.fr/pub/EUREF-TN-1-Mar-04-2024.pdf).
'''
import numpy
import pytest

from etrsitrs import convert

# Positions in metres of the example station, per frame and epoch
ITRF = [(2010.0, 'ITRF2020', [4027893.6750, 307045.9069, 4919475.1721]),
        (2010.0, 'ITRF2014', [4027893.6719, 307045.9064, 4919475.1704]),
        (2010.0, 'ITRF2000', [4027893.6812, 307045.9082, 4919475.1547]),
        (2020.0, 'ITRF2020', [4027893.5389, 307046.0755, 4919475.2745]),
        (2020.0, 'ITRF2014', [4027893.5358, 307046.0740, 4919475.2748]),
        (2020.0, 'ITRF2000', [4027893.5505, 307046.0772, 4919475.2456])]

ETRF2000 = {2010.0: [4027894.0053, 307045.5939, 4919474.9083],
            2020.0: [4027894.0033, 307045.5889, 4919474.9047]}

# The examples are rounded to 0.1 mm
TOLERANCE_M = 0.0002


@pytest.mark.parametrize('epoch, frame, xyz_m', ITRF)
def test_itrf_to_etrf2000(epoch, frame, xyz_m):
    result = convert(numpy.array(xyz_m), frame, 'ETRF2000', epoch)
    assert numpy.allclose(result, ETRF2000[epoch], rtol=0, atol=TOLERANCE_M)


@pytest.mark.parametrize('epoch, frame, xyz_m', ITRF)
def test_etrf2000_to_itrf(epoch, frame, xyz_m):
    result = convert(numpy.array(ETRF2000[epoch]), 'ETRF2000', frame, epoch)
    assert numpy.allclose(result, xyz_m, rtol=0, atol=TOLERANCE_M)
