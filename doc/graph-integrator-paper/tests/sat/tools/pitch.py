import sys, json, numpy as np
def bx(q):
    q0, q1, q2, q3 = q
    return np.array([q0*q0 + q1*q1 - q2*q2 - q3*q3, 2*(q1*q2 + q0*q3), 2*(q1*q3 - q0*q2)])
for path in sys.argv[1:]:
    inst = [json.loads(l) for l in open(path)]; inst = [r for r in inst if r['record'] == 'instant']
    t = np.array([r['t'] for r in inst]); P = np.array([r['place'] for r in inst]); V = np.array([r['velocity'] for r in inst])
    ex = np.array([bx(r['euler']) for r in inst]); vn = np.linalg.norm(V, axis=1); rhat = P / np.linalg.norm(P, axis=1)[:, None]
    pitch = np.degrees(np.arcsin(np.einsum('ij,ij->i', ex, rhat))); gamma = np.degrees(np.arcsin(np.einsum('ij,ij->i', V / vn[:, None], rhat)))
    f = vn * np.einsum('ij,ij->i', ex, V) / vn
    k = np.argmin(abs(t - 2998.9))
    print(path.split('/')[-2], f'pitch at perigee {pitch[k]:+.3f} deg; largest |pitch| {abs(pitch).max():.3f} deg; misalignment +-300 s: '
          f'{pitch[k-30]-gamma[k-30]:+.3f} {pitch[k+30]-gamma[k+30]:+.3f} deg; v cos peaks at {t[np.argmax(f)]:.1f} s')
# the end of the orbit against its start
for path in sys.argv[1:]:
    inst = [json.loads(l) for l in open(path)]; inst = [r for r in inst if r['record'] == 'instant']
    P = np.array([r['place'] for r in inst]); ex = np.array([bx(r['euler']) for r in inst]); rhat = P / np.linalg.norm(P, axis=1)[:, None]
    pitch = np.degrees(np.arcsin(np.einsum('ij,ij->i', ex, rhat)))
    print('   ', path.split('/')[-2], f'pitch at the end {pitch[-1]:+.3f} deg, its rate over the last step {(pitch[-1]-pitch[-2])/10:+.5f} deg/s against the first {(pitch[1]-pitch[0])/10:+.5f}')
