"""Run the seeded SP 800-90B permutation test (bit-exact with ea_iid, one thread)
for many seeds on one file. Writes one JSON line per seed with all counters, so
both readings of Fig. 4 (<=5 / >=9995) and of its text (<5 / >9995) can be scored."""
import sys, json, time, numpy as np
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'suite'))
import sp80090b_iid as I
path, w, s0, s1, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
d = I.read_data(np.fromfile(path, dtype=np.uint8), w)
rawmean, median = I.calc_stats(d)
with open(out, 'a') as f:
    for k in range(s0, s1):
        seed = [0x9E3779B97F4A7C15 ^ k, 0xD1B54A32D192ED03 + k, 0x8CB92BA72F3D8DD7 * (k + 1) % 2**64, 0x2545F4914F6CDD1D + 7 * k]
        t = time.time()
        p = I.permutation_tests(d, rawmean, median, seed)
        f.write(json.dumps({'seed_index': k, 'shuffles': p['shuffles'], 'counts': p['counts'],
                            'pass': p['pass'], 'sec': round(time.time() - t, 1)}) + '\n'); f.flush()
