import numpy as np
import matplotlib.pyplot as plt

q = 1.0

def f(x, y, p):
    return 1 - x*y

def g(x, y, p):
    return p*y*(x - (1 + q)/(q + y))

def rk4_step(x, y, h, p):
    k1 = h*f(x, y, p);               
    l1 = h*g(x, y, p)
    k2 = h*f(x + k1/2, y + l1/2, p); 
    l2 = h*g(x + k1/2, y + l1/2, p)
    k3 = h*f(x + k2/2, y + l2/2, p); 
    l3 = h*g(x + k2/2, y + l2/2, p)
    k4 = h*f(x + k3, y + l3, p);     
    l4 = h*g(x + k3, y + l3, p)
    return x + (k1 + 2*k2 + 2*k3 + k4)/6, y + (l1 + 2*l2 + 2*l3 + l4)/6

h = 0.001
eps = 1e-4
x_rest, y_rest = 1.0, 1.0

def find_cycle(p, x0, y0):
    # сечение y = y_rest, x > x_rest 
    x, y = x0, y0
    xp = None
    while True:
        xn, yn = rk4_step(x, y, h, p)
        if x > x_rest and xn > x_rest and (y - y_rest)*(yn - y_rest) < 0:
            xs = x + (y_rest - y)*(xn - x)/(yn - y)
            if xp is not None and abs(xs - xp) < eps:
                break
            xp = xs
        x, y = xn, yn
        if abs(x) > 100 or abs(y) > 100:
            return None
    X, Y = [xn], [yn]
    x, y = xn, yn
    while True:
        xn, yn = rk4_step(x, y, h, p)
        X.append(xn); Y.append(yn)
        if x > x_rest and xn > x_rest and (y - y_rest)*(yn - y_rest) < 0:
            break
        x, y = xn, yn
    return np.array(X), np.array(Y)

p_list = [2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 25.0]
periods = []
plt.figure(figsize=(6, 6))
for p in p_list:
    X, Y = find_cycle(p, 1.5, 1.0)
    T = len(X)*h
    periods.append(T)
    print(f"p = {p}: n = {len(X)}, T = n*h = {T:.3f}")
    plt.plot(X, Y, label=f"p = {p}")
plt.plot(x_rest, y_rest, "ro")
plt.xlabel("x"); plt.ylabel("y"); plt.grid(True); plt.legend()
plt.title(f"Предельные циклы, q = {q}")
plt.savefig("limit_cycles.png", dpi=120)

plt.figure(figsize=(6, 4))
plt.plot(p_list, periods, "o-")
plt.xlabel("p"); plt.ylabel("T"); plt.grid(True)
plt.title(f"Период T(p), q = {q}")
plt.savefig("period.png", dpi=120)
plt.show()