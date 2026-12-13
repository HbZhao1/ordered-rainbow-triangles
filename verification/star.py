"""Exact arithmetic for the two estimates in the correction lemma."""
from fractions import Fraction as R


def check():
    assert __debug__
    budget = R('.0075')
    assert R('.2501') - R('.049') / 2 >= R('.225')
    assert R('.4483') - R('.384') - R('.049') > 0
    for c in map(R, ('.308', '.384')):
        value = (R('.2501')**2 / 2 + (c - R('.3018')) * R('.225')
                 - (c + R('.0519'))**2 / 4)
        assert value > 0
        print('c =', c, 'lower bound at D^- =', value)

    # The two quadratics agree at three distinct rational arguments.
    for t in (0, 1, 2):
        bound = (R('.05') * t + (t - R('.2746'))**2 / 4
                 - (R('.692') - t) * (t - R('.3046')) / 2)
        assert bound == R('.75') * (t - R('.3904'))**2 + R('.00993377')
    assert R('.00993377') > budget
    assert budget / R('.05') == R('.15')
    assert R('.3046') - R('.15') >= 2 * R('.05')
    assert R('.308') - R('.15') - R('.3895') / 4 >= R('.05')

    assert R('.018') * (1 - R('.018') / R('.15')) < R('.016')
    assert 4 * R('.016') == R('.064')
    assert 3 * R('.016') == R('.048')
    assert R('.048') - R('.09') / 3 == R('.018')
    assert R('.076') + 2 * R('.017') == R('.11')
    for q in map(R, ('.064', '.09', '.15')):
        h = max(R('.018'), R('.048') - q / 3)
        bound = R('.1143') * q - q*q / 2 + R('.11') * h - R('.017')**2
        assert bound >= R('.007586') > budget
        print('Q =', q, 'lower bound =', bound)
    assert R('.308') - R('.2746') > 2 * R('.016')


if __name__ == '__main__':
    check()
