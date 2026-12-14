import json
import math
from pathlib import Path

R = 8.31446261815324
NU = 0.1
V0 = 3.0e-3
T0 = 300.0
TW = 300.0
CV = 5.0 * R / 2.0
C = NU * CV
GAMMA = 1.0 + R / CV


def volume(t, tau, r):
    z = min(1.0, max(0.0, t / tau))
    s = 3.0 * z * z - 2.0 * z * z * z
    return V0 * (1.0 - (1.0 - 1.0 / r) * s)


def volume_rate(t, tau, r):
    z = min(1.0, max(0.0, t / tau))
    return -V0 * (1.0 - 1.0 / r) * (6.0 * z - 6.0 * z * z) / tau


def rhs(t, temp, tau, r, k):
    v = volume(t, tau, r)
    dv = volume_rate(t, tau, r)
    pressure = NU * R * temp / v
    return (k * (TW - temp) - pressure * dv) / C


def rk4(tau, r=3.0, k=1.0, steps=10000, keep=201):
    dt = tau / steps
    t = 0.0
    temp = T0
    work_by = 0.0
    heat_to = 0.0
    entropy_prod = 0.0
    records = []
    next_keep = 0

    def rates(time, value):
        v = volume(time, tau, r)
        dv = volume_rate(time, tau, r)
        pressure = NU * R * value / v
        return (
            rhs(time, value, tau, r, k),
            pressure * dv,
            k * (TW - value),
            k * (TW - value) ** 2 / (value * TW),
        )

    for i in range(steps + 1):
        if i * (keep - 1) >= next_keep * steps or i == steps:
            v = volume(t, tau, r)
            records.append({
                "t": t,
                "x": t / tau,
                "T": temp,
                "V_l": 1000.0 * v,
                "p_kPa": NU * R * temp / v / 1000.0,
            })
            next_keep += 1
        if i == steps:
            break

        k1 = rates(t, temp)
        k2 = rates(t + dt / 2.0, temp + dt * k1[0] / 2.0)
        k3 = rates(t + dt / 2.0, temp + dt * k2[0] / 2.0)
        k4 = rates(t + dt, temp + dt * k3[0])
        temp += dt * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]) / 6.0
        work_by += dt * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]) / 6.0
        heat_to += dt * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]) / 6.0
        entropy_prod += dt * (k1[3] + 2.0 * k2[3] + 2.0 * k3[3] + k4[3]) / 6.0
        t += dt

    delta_u = C * (temp - T0)
    return {
        "tau": tau,
        "r": r,
        "K": k,
        "Tf": temp,
        "work_by": work_by,
        "work_input": -work_by,
        "Q": heat_to,
        "delta_U": delta_u,
        "balance_residual": delta_u - (heat_to - work_by),
        "entropy_prod": entropy_prod,
        "records": records,
    }


def implicit_euler(tau, r=3.0, k=1.0, steps=1000):
    dt = tau / steps
    temp = T0
    work_by = 0.0
    heat_to = 0.0
    for i in range(steps):
        t0 = i * dt
        t1 = (i + 1) * dt
        v0 = volume(t0, tau, r)
        p0 = NU * R * temp / v0
        v1 = volume(t1, tau, r)
        dv1 = volume_rate(t1, tau, r)
        coeff = k / C + (R / CV) * dv1 / v1
        next_temp = (temp + dt * k * TW / C) / (1.0 + dt * coeff)
        p1 = NU * R * next_temp / v1
        work_by += 0.5 * (p0 + p1) * (v1 - v0)
        heat_to += 0.5 * k * ((TW - temp) + (TW - next_temp)) * dt
        temp = next_temp
    delta_u = C * (temp - T0)
    return {
        "Tf": temp,
        "work_input": -work_by,
        "Q": heat_to,
        "delta_U": delta_u,
        "balance_residual": delta_u - (heat_to - work_by),
    }


def find_tau_for_temperature(target=360.0, r=3.0, k=1.0):
    lo, hi = 0.1, 100.0
    flo = rk4(lo, r, k, steps=12000, keep=2)["Tf"] - target
    fhi = rk4(hi, r, k, steps=12000, keep=2)["Tf"] - target
    assert flo > 0.0 and fhi < 0.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        fm = rk4(mid, r, k, steps=12000, keep=2)["Tf"] - target
        if fm > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main(output_dir=Path("results")):
    output_dir.mkdir(parents=True, exist_ok=True)
    out = output_dir / "a3_results.json"
    taus = [0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0]
    sweep = [rk4(tau, steps=14000, keep=2) for tau in taus]
    if not all(left["Tf"] > right["Tf"] for left, right in zip(sweep, sweep[1:])):
        raise ArithmeticError("Конечная температура не убывает на расчётной сетке.")
    curves = {str(tau): rk4(tau, steps=16000, keep=101) for tau in [0.5, 5.0, 50.0]}
    tau_star = find_tau_for_temperature()
    root_case = rk4(tau_star, steps=20000, keep=101)

    reference = rk4(10.0, steps=200000, keep=2)
    convergence = []
    for steps in [25, 50, 100, 200, 400, 800]:
        r4 = rk4(10.0, steps=steps, keep=2)
        ie = implicit_euler(10.0, steps=steps)
        convergence.append({
            "steps": steps,
            "dt": 10.0 / steps,
            "rk4_Tf": r4["Tf"],
            "rk4_error_K": abs(r4["Tf"] - reference["Tf"]),
            "implicit_Tf": ie["Tf"],
            "implicit_error_K": abs(ie["Tf"] - reference["Tf"]),
        })

    adiabatic_tf = T0 * 3.0 ** (GAMMA - 1.0)
    adiabatic_work = C * (adiabatic_tf - T0)
    isothermal_work = NU * R * T0 * math.log(3.0)
    thermal_time = C / 1.0

    checks = {
        "gamma": GAMMA,
        "thermal_time_s": thermal_time,
        "adiabatic_Tf_K": adiabatic_tf,
        "adiabatic_work_input_J": adiabatic_work,
        "isothermal_work_input_J": isothermal_work,
        "tau_for_360K_s": tau_star,
        "root_case": {k: v for k, v in root_case.items() if k != "records"},
        "reference_tau10": {k: v for k, v in reference.items() if k != "records"},
    }
    data = {"checks": checks, "sweep": [{k: v for k, v in x.items() if k != "records"} for x in sweep], "curves": curves, "convergence": convergence}
    out.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")

    print(json.dumps(checks, ensure_ascii=False, indent=2))
    print("\nSWEEP")
    for row in sweep:
        print(f"tau={row['tau']:6.1f} s  Tf={row['Tf']:8.3f} K  Win={row['work_input']:8.3f} J  Q={row['Q']:8.3f} J  Sprod={row['entropy_prod']:.6f} J/K")
    print("\nCONVERGENCE AT tau=10 s")
    for row in convergence:
        print(row)
    return data


if __name__ == "__main__":
    main()
