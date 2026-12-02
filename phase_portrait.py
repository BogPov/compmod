import numpy as np
import matplotlib.pyplot as plt

def fx(x, y):
    return 1 - x*y

def fy(x, y, p, q):
    return p*y*(x - (1 + q)/(q + y))

def rk4_step(x, y, h, p, q):
    k1 = fx(x, y);                    
    l1 = fy(x, y, p, q)
    k2 = fx(x+h/2*k1, y+h/2*l1);      
    l2 = fy(x+h/2*k1, y+h/2*l1, p, q)
    k3 = fx(x+h/2*k2, y+h/2*l2);      
    l3 = fy(x+h/2*k2, y+h/2*l2, p, q)
    k4 = fx(x+h*k3, y+h*l3);          
    l4 = fy(x+h*k3, y+h*l3, p, q)
    return (x + h/6*(k1 + 2*k2 + 2*k3 + k4),
            y + h/6*(l1 + 2*l2 + 2*l3 + l4))

def integrate(x0, y0, h, n, p, q):
    x0 = np.asarray(x0, float)
    y0 = np.asarray(y0, float)
    xs = np.empty((n + 1, len(x0)))
    ys = np.empty((n + 1, len(x0)))
    xs[0], ys[0] = x0, y0
    for i in range(n):
        xs[i+1], ys[i+1] = rk4_step(xs[i], ys[i], h, p, q)
    return xs, ys

p, q, h, n = 12.0, 1.0, 0.005, 60000

# Окно графика
XMIN, XMAX = 0.0, 5.0
YMIN, YMAX = 0.0, 50.0

# стартовые точки
right = [(XMAX + 0.5, y) for y in np.linspace(0.3, 7.0, 8)]
top   = [(x, YMAX + 0.5) for x in np.linspace(0.2, 3.0, 8)]
left  = [(XMIN - 0.5, y) for y in np.linspace(0.5, 7.0, 6)]
starts = np.array(right + top + left  + [(1.0, 1.03)] + [(1.0, 1.05)])
x0, y0 = starts[:, 0], starts[:, 1]

xs, ys = integrate(x0, y0, h, n, p, q)

fig, ax = plt.subplots(figsize=(8, 7))
for j in range(len(x0)):
    ax.plot(xs[:, j], ys[:, j], lw=0.8, color="navy", alpha=0.45)
ax.plot(1, 1, "kx", ms=9, mew=2)
ax.set_xlim(XMIN, XMAX)
ax.set_ylim(YMIN, YMAX)
ax.set_xlabel("x", fontsize=12)
ax.set_ylabel("y", fontsize=12)
ax.set_title(f"Фазовый портрет (p={p}, q={q})", fontsize=13)
ax.grid(alpha=0.3)
fig.tight_layout()
plt.show()