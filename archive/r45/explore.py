import sys, numpy as np
X = np.loadtxt(sys.argv[1], delimiter=",")
print("shape", X.shape)
yr, mo, dy = X[:, 1], X[:, 2], X[:, 3]
for j in range(X.shape[1]):
    c = X[:, j]; miss = c == 999999; v = c[~miss]; nz = (v != 0).mean() if len(v) else 0
    first = np.argmax(~miss) if (~miss).any() else -1
    print("col %2d | missing %5d | first valid %4d-%02d-%02d | min %10.4f | max %10.4f | mean %10.4f | share nonzero %.3f" % (
        j + 1, miss.sum(), yr[first], mo[first], dy[first], v.min(), v.max(), v.mean(), nz))
