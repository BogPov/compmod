# compmod

Численное моделирование динамической системы методом Рунге–Кутты 4-го порядка:

```
x' = 1 - x * y
y' = p * y * (x - (1 + q) / (q + y))
```

## Файлы

- `phase_portrait.py` — построение фазового портрета.
- `limit_cycle.py` — поиск предельных циклов и зависимости периода `T(p)` (сохраняет `limit_cycles.png` и `period.png`).
- `bifurcation_diagram.py` — бифуркационная диаграмма по параметру `p`.

## Запуск

```bash
pip install numpy matplotlib
python phase_portrait.py
```
