import numpy as np
import matplotlib.pyplot as plt

q = 1.0
h = 0.01
n = 50000
skip = 30000

def fx(x, y):
    return 1 - x*y

def fy(x, y, p):
    return p*y*(x - (1 + q)/(q + y))

def rk4_step(x, y, p):
    k1 = h*fx(x, y)                  
    l1 = h*fy(x, y, p)
    k2 = h*fx(x + k1/2, y + l1/2)     
    l2 = h*fy(x + k1/2, y + l1/2, p)
    k3 = h*fx(x + k2/2, y + l2/2)    
    l3 = h*fy(x + k2/2, y + l2/2, p)
    k4 = h*fx(x + k3, y + l3)        
    l4 = h*fy(x + k3, y + l3, p)
    return (x + (k1 + 2*k2 + 2*k3 + k4)/6,
            y + (l1 + 2*l2 + 2*l3 + l4)/6)

# точка покоя
def eigenvalues(p):
    A = np.array([[-1.0, -1.0], [p, p/(1 + q)]])
    return np.linalg.eigvals(A)

def kind(p):
    l1, l2 = eigenvalues(p)
    if abs(l1.imag) > 1e-12:
        return "устойчивый фокус" if l1.real < 0 else "неустойчивый фокус"
    return "устойчивый узел" if l1.real < 0 else "неустойчивый узел"

# Точки бифуркации
s_minus = (np.sqrt(1 + q) - np.sqrt(q))**2
s_plus = (np.sqrt(1 + q) + np.sqrt(q))**2
p1 = (1 + q)*s_minus
p0 = 1 + q
p2 = (1 + q)*s_plus
p_max = 1.15*p2
bif = [0.0, p1, p0, p2, p_max]

def cycle_x(p):
    # min и max x на предельном цикле при данном p
    x, y = 1.1, 1.1
    x_min, x_max = 1e9, -1e9
    for i in range(n):
        x, y = rk4_step(x, y, p)
        if i >= skip:
            x_min = min(x_min, x)
            x_max = max(x_max, x)
    return x_min, x_max

# предельные циклы ищем только там, где точка покоя неустойчива (p > p0)
ps_cycle = np.linspace(p0, p_max, 100)
lows, highs = [], []
for p in ps_cycle:
    lo, hi = cycle_x(p)
    lows.append(lo)
    highs.append(hi)

colors = {"устойчивый узел": "tab:blue", "устойчивый фокус": "tab:green",
          "неустойчивый фокус": "tab:orange", "неустойчивый узел": "tab:red"}

plt.figure(figsize=(10, 5))
for a, b in zip(bif[:-1], bif[1:]):
    k = kind((a + b)/2)
    plt.axvspan(a, b, color=colors[k], alpha=0.25, label=k)
for pb in (p1, p0, p2):
    plt.axvline(pb, color="k", lw=1)
    plt.text(pb, 0.55, f"p = {pb:.3f}", rotation=90, va="bottom", ha="right")

plt.plot([0, p_max], [1, 1], "b-", lw=2, label="точка покоя x = 1")
plt.plot(ps_cycle, highs, "r-", lw=2, label="предельный цикл (max x, min x)")
plt.plot(ps_cycle, lows, "r-", lw=2)

plt.xlim(0, p_max)
plt.xlabel("p")
plt.ylabel("x")
plt.title(f"Бифуркационная диаграмма (q = {q})")
plt.grid(alpha=0.3)
plt.legend(fontsize=8, loc="upper left")
plt.show()