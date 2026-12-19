
import json, os, sys, subprocess, fcntl
Q, port = sys.argv[1], sys.argv[2]; W = os.path.dirname(os.path.dirname(os.path.abspath(Q)))
while True:
    with open(Q + '.lock', 'a') as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        q = json.load(open(Q))
        if not q: break
        t = q.pop(0); json.dump(q, open(Q, 'w'))
    gold, out, job, seed, nat = t
    env = dict(os.environ)
    if nat: env['NATURAL_INPUT'] = W + '/data_nat/natural_input.tsv'
    subprocess.run([sys.executable, W + '/exp/run_grid.py', gold, out, port, job, '--seed', str(seed)], env=env)
