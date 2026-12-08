#!/usr/bin/env python3
import csv
import math
import sys

def to_float(x):
    try:
        v = float(x)
        return None if math.isnan(v) else v
    except:
        return None

def col(rows, name):
    return [to_float(r[name]) for r in rows]

def clean(values):
    return [v for v in values if v is not None]

with open('dyna_stn_slots.csv', newline='') as f:
    rows = list(csv.DictReader(f))

slots = clean(col(rows, 'slot'))

print(f'Slots recorded: {len(rows)}')
for k in ['Q', 'C_Q', 'dO', 'ctrlBytes', 'migrations', 'avgTm_s', 'avgDown_s', 'totalDown_s', 'converge_ms', 'routeCalc_ms', 'lsaPkts']:
    v = clean(col(rows, k))
    if v:
        print(f'{k:18s}: mean={sum(v)/len(v):.3f} min={min(v):.3f} max={max(v):.3f}')

try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
except ImportError:
    print('matplotlib not available')
    sys.exit(0)

fig, axes = plt.subplots(3, 2, figsize=(13, 10))
fig.suptitle('Dyna-STN fixed baseline metrics', fontsize=14)

ax = axes[0, 0]
ax.plot(slots, col(rows, 'Q'), marker='o', label='Q(t) = fn + fl')
ax.plot(slots, col(rows, 'C_Q'), marker='s', label='O_state(Q)')
ax.set_title('Dynamic bindings and state overhead')
ax.set_xlabel('Slot')
ax.legend()
ax.grid(True, alpha=0.3)

ax = axes[0, 1]
ax.plot(slots, col(rows, 'fn'), marker='o', label='Node bindings fn')
ax.plot(slots, col(rows, 'fl'), marker='s', label='Link bindings fl')
ax.plot(slots, col(rows, 'migrations'), marker='^', label='Migrations')
ax.set_title('DDTM bindings and migrations')
ax.set_xlabel('Slot')
ax.legend()
ax.grid(True, alpha=0.3)

ax = axes[1, 0]
ax.plot(slots, col(rows, 'routeCalc_ms'), marker='o', label='Route calculation')
ax.plot(slots, col(rows, 'converge_ms'), marker='s', label='Convergence')
ax.set_title('Routing management plane time')
ax.set_xlabel('Slot')
ax.set_ylabel('ms')
ax.legend()
ax.grid(True, alpha=0.3)

ax = axes[1, 1]
ax.plot(slots, col(rows, 'lsaPkts'), marker='o', label='LSA packets')
ax.plot(slots, col(rows, 'helloPkts'), marker='s', label='Hello packets')
ax.set_title('Routing control messages')
ax.set_xlabel('Slot')
ax.legend()
ax.grid(True, alpha=0.3)

ax = axes[2, 0]
ax.plot(slots, col(rows, 'changedLinks'), marker='o', label='Changed VNs (OSPF)')
ax.plot(slots, col(rows, 'delta_fl'), marker='s', label='Delta links (Hamming)')
ax.plot(slots, col(rows, 'dO'), marker='^', label='Delta O_state')
ax.set_title('Topology dynamics')
ax.set_xlabel('Slot')
ax.legend()
ax.grid(True, alpha=0.3)

ax = axes[2, 1]
ax.plot(slots, col(rows, 'avgTm_s'), marker='o', label='Avg migration time (s)')
ax.plot(slots, col(rows, 'avgDown_s'), marker='s', label='Avg downtime (s)')
ax.set_title('Service migration (real RIB/FIB + active links)')
ax.set_xlabel('Slot')
ax.set_ylabel('seconds')
ax.legend()
ax.grid(True, alpha=0.3)

plt.tight_layout()
out = 'dyna_stn_results.png'
plt.savefig(out, dpi=140, bbox_inches='tight')
print(f'Plot saved to {out}')
