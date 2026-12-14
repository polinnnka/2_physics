import json
import math
from pathlib import Path

from simulation import C, GAMMA, NU, R, T0, TW, V0, implicit_euler, rk4


def compact(result):
    return {key: value for key, value in result.items() if key != "records"}


def trapz(values, coordinates):
    return sum(
        (a + b) / 2 * (x1 - x0)
        for a, b, x0, x1 in zip(values, values[1:], coordinates, coordinates[1:])
    )


base = json.loads(Path("results/a3_results.json").read_text(encoding="utf-8"))
root_time = base["checks"]["tau_for_360K_s"]
root = rk4(root_time, steps=10000, keep=10001)
records = root["records"]
temperatures = [point["T"] for point in records]
times = [point["t"] for point in records]
volumes = [point["V_l"] / 1000 for point in records]
pressures = [point["p_kPa"] * 1000 for point in records]
work = trapz(pressures, volumes)
heat = trapz([TW - temperature for temperature in temperatures], times)
delta_u = C * (root["Tf"] - T0)
entropy_gas = C * math.log(root["Tf"] / T0) + NU * R * math.log(volumes[-1] / V0)
entropy_wall = -heat / TW
adiabatic = rk4(5, k=0, steps=10000, keep=101)
adiabatic_error = max(
    abs((point["T"] / T0) * (point["V_l"] / (1000 * V0)) ** (GAMMA - 1) - 1)
    for point in adiabatic["records"]
)
variations = [
    compact(rk4(5, r=r, k=k, steps=10000, keep=2))
    for r, k in [(2, 1), (3, 0), (3, 0.5), (3, 1), (3, 5), (4, 1)]
]
ref = rk4(50, k=5, steps=100000, keep=2)["Tf"]
fast_exchange = [
    {
        "steps": steps,
        "dt": 50 / steps,
        "rk4": rk4(50, k=5, steps=steps, keep=2)["Tf"],
        "implicit": implicit_euler(50, k=5, steps=steps)["Tf"],
    }
    for steps in [20, 50, 100, 200]
]
ratios = [
    compact(rk4(t, k=k, steps=10000, keep=2))
    for t, k in [(10, 0.5), (5, 1), (1, 5)]
]
checks = {
    "root_quadrature": {
        "W": work, "Q": heat, "delta_U": delta_u, "residual_J": delta_u - (heat - work),
        "entropy_gas": entropy_gas, "entropy_wall": entropy_wall,
        "entropy_total": entropy_gas + entropy_wall,
    },
    "adiabatic": compact(adiabatic),
    "adiabatic_invariant_relative_error": adiabatic_error,
    "variations": variations,
    "fast_exchange": fast_exchange,
    "fast_exchange_reference": ref,
    "matched_ratios": ratios,
}
if abs(checks["root_quadrature"]["residual_J"]) >= 1e-4:
    raise ArithmeticError("Невязка энергетического баланса превышает допуск.")
if adiabatic_error >= 1e-12:
    raise ArithmeticError("Численное решение не прошло проверку адиабатического закона.")
if abs(checks["root_quadrature"]["entropy_total"] - root["entropy_prod"]) >= 1e-7:
    raise ArithmeticError("Два способа расчёта производства энтропии дали разные результаты.")
Path("results/a3_report_checks.json").write_text(json.dumps(checks, indent=2), encoding="utf-8")
print("Квадратуры:", checks["root_quadrature"])
print("Адиабата:", checks["adiabatic"], adiabatic_error)
for row in variations:
    print(row["r"], row["K"], row["Tf"], row["work_input"])
print("Быстрый теплообмен:", ref, fast_exchange)
print("Одинаковое отношение:", [(r["tau"], r["K"], r["Tf"], r["work_input"]) for r in ratios])
