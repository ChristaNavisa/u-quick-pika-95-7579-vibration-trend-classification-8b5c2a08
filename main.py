import math, os
I = os.getenv("MAKEFUN_INPUT_DIR","/input")
O = os.getenv("MAKEFUN_OUTPUT_DIR","/output")
f = os.listdir(I)[0]
d = eval(open(I + "/" + f).read())
T = d["timestamps"]
L = [math.log(v) for v in d["values"]]
s = sorted(L)
g, y = max((s[i + 1] - s[i], i) for i in range(len(s) - 1))
A = list(zip(T, L))
if g > 0.3:
    c = (s[y] + s[y + 1]) / 2
    H = [p for p in A if p[1] > c]
    W = [p for p in A if p[1] <= c]
    if len(H) > 5 < len(W) and (W[-1][0] > H[0][0] or H[-1][0] - H[0][0] < 14 <= W[-1][0] - W[0][0]):
        A = H
n = len(A)
a = "no_change"
o = "null"
if n < 15 or A[-1][0] - A[0][0] < 14:
    a = "insufficient_data"
else:
    v = [x[1] for x in A]
    b = sorted(v[:6])[3]
    w = sorted(v[-7:])[3]
    t = b + max(0.15, 0.12 * (w - b))
    j = next((k for k in range(6, n - 2) if min(v[k:k + 3]) > t), None)
    if j is not None and n - j > 6 and A[-1][0] - A[j][0] >= 14:
        k = j
        while k > 6 and v[k - 1] > t:
            k -= 1
        o = A[k][0]
        d = sorted(v[j:j + 7])[3] - b
        e = w - b
        a = "spike_recovery" if d > 0.25 and e < 0.65 * d else ("sustained_rise" if e - d > 0.1 else "step_stable")
open(O + "/" + f[:-2] + "out", "w").write('{"label":"%s","onset_time":%s}' % (a, o) + "\n")
