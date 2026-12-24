"""Parse the estimates that ea_non_iid prints for one file."""
import math
import re

NAMES = ['MCV (6.3.1)', 'Collision (6.3.2)', 'Markov (6.3.3)', 'Compression (6.3.4)', 't-Tuple (6.3.5)',
         'LRS (6.3.6)', 'MultiMCW (6.3.7)', 'Lag (6.3.8)', 'MultiMMC (6.3.9)', 'LZ78Y (6.3.10)']
FLOAT = r'([-+0-9.eE]+)'


def _h(p):
    return -math.log2(p) if p > 0 else float('inf')


def parse_ea(text, tag='Literal'):
    """Estimates in bits from the 'Literal' lines, or from the 'Bitstring' lines
    of a multi-bit file, together with the printed 6-decimal values and the SHA-256."""
    lit = {}
    m = re.search(r'%s MCV' % tag + r' Estimate:.*p_u = ' + FLOAT, text)
    lit['MCV (6.3.1)'] = _h(min(1.0, float(m.group(1))))
    m = re.search(r'%s Collision' % tag + r' Estimate:.*?, p = ' + FLOAT, text)
    lit['Collision (6.3.2)'] = _h(float(m.group(1)))
    m = re.search(r'%s Markov' % tag + r' Estimate:.*p_max = ' + FLOAT, text)
    lit['Markov (6.3.3)'] = min(1.0, _h(float(m.group(1))) / 128)
    m = re.search(r'%s Compression' % tag + r' Estimate:.*?, p = ' + FLOAT, text)
    lit['Compression (6.3.4)'] = _h(float(m.group(1))) / 6 if m else None   # b = 6 bits per block
    m = re.search(r'%s t-Tuple' % tag + r' Estimate:.*p_u = ' + FLOAT, text)
    lit['t-Tuple (6.3.5)'] = _h(min(1.0, float(m.group(1))))
    m = re.search(r'%s LRS' % tag + r' Estimate:.*p_u = ' + FLOAT, text)
    lit['LRS (6.3.6)'] = _h(min(1.0, float(m.group(1))))
    for key, tg in [('MultiMCW (6.3.7)', 'MultiMCW'), ('Lag (6.3.8)', 'Lag'),
                    ('MultiMMC (6.3.9)', 'MultiMMC'), ('LZ78Y (6.3.10)', 'LZ78Y')]:
        line = re.search(r'%s %s Prediction Estimate:(.*)' % (tag, tg), text).group(1)
        pg = float(re.search(r"Pglobal' = " + FLOAT, line).group(1))
        pl = re.search(r'Plocal = ' + FLOAT, line)
        p = max(pg, float(pl.group(1))) if pl else pg
        p = max(p, 0.5)          # predictionEstimate starts curMax at 1/k with k = 2
        lit[key] = _h(min(1.0, p))
    printed = [float(v) for v in re.findall(r'Estimate = ' + FLOAT + r' / 1 bit', text)]
    sha = re.search(r'SHA-256 hash ([0-9a-f]+)', text).group(1)
    return lit, printed, sha
