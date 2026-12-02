import math
from constants_and_models import (
    AirConstants,
    AirMode,
    AirSettings,
    AtmosphereResult,
    ValidityCode,
)

# Табличные данные стандартной атмосферы по ГОСТ 4401-81
_H_GEOM_TAB = [
    -2000.0, 0.0, 11019.0, 20063.0, 32162.0, 47350.0, 51412.0, 71802.0,
    86152.0, 95411.0, 104128.0, 120000.0, 140000.0, 160000.0, 200000.0, 250000.0,
]
_H_GEOPOT_TAB = [
    -2000.0, 0.0, 11000.0, 20000.0, 32000.0, 47000.0, 51000.0, 71000.0,
    85000.0, 94000.0, 102450.0, 117777.0, 140000.0, 160000.0, 200000.0, 250000.0,
]
_BETA_TAB = [
    x / 1000.0 for x in [
        -6.5, -6.5, 0.0, 1.0, 2.8, 0.0, -2.8, -2.0,
        0.0, 3.0, 11.0, 11.259, 6.8 / 10.0, 3.97 / 10.0, 1.75 / 10.0, 0.57 / 10.0,
    ]
]
_T_TAB = [
    301.15, 288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65,
    186.65, 186.525, 211.752, 334.417, 559.6, 695.6, 854.4, 941.9,
]
_P_TAB = [
    127774.0, 101325.0, 22632.0, 5474.87, 868.014, 110.906, 66.9384, 3.95639,
    0.35, 0.07, 0.0143661, 0.00266618, 0.000826375, 0.000303620, 0.0000853025, 0.0000247564,
]


def _transport_props(t_kelvin: float, ro: float, consts: AirConstants) -> tuple[float, float, float, float]:
    """Считает скорость звука [м/с], динамическую [Па*с] и кинематическую [м^2/с] вязкость и теплопроводность [Вт/(м*К)]."""
    a = 20.046796 * math.sqrt(max(t_kelvin, 0.0))
    mu = 1.458e-6 * (t_kelvin ** 1.5) / (t_kelvin + 110.4)
    nu = mu / ro if ro > 0.0 else 0.0
    ka = 2.648151e-3 * (t_kelvin ** 1.5) / (t_kelvin + 254.4 * (10.0 ** (-12.0 / t_kelvin)))
    return a, mu, nu, ka


def compute_atmosphere(
    height_m: float,
    mode: AirMode = AirMode.GOST_4401_81,
    settings: AirSettings = AirSettings(),
    consts: AirConstants = AirConstants(),
) -> AtmosphereResult:
    """
    Рассчитывает параметры атмосферы для геометрической высоты height_m [м].
    При выходе за диапазон [-2000, 250000] м в режиме ГОСТ 4401-81 зажимает высоту
    по соответствующей границе таблицы и выставляет код валидности.
    """
    if mode is AirMode.STANDARD_SEA_LEVEL:
        t = 273.15 + settings.dt_kelvin
        ro = 1.225 * (1.0 + settings.dro_percent / 100.0)
        p = ro * consts.r_specific * t
        a, mu, nu, ka = _transport_props(t, ro, consts)
        return AtmosphereResult(
            p=p,
            t=t,
            ro=ro,
            a=a,
            mu=mu,
            nu=nu,
            ka=ka,
            validity=ValidityCode.OK,
            note="Стандартные условия на уровне моря.",
        )

    if mode is not AirMode.GOST_4401_81:
        raise ValueError(f"Неизвестный режим атмосферы: {mode}")

    h_min = _H_GEOM_TAB[0]
    h_max = _H_GEOM_TAB[-1]

    if height_m < h_min:
        h_eff = h_min
        validity = ValidityCode.BELOW_MIN_ALT
        note = f"Высота {height_m:.1f} м ниже границы {h_min:.1f} м; расчёт выполнен по нижней границе (не отражает реальные условия)."
    elif height_m > h_max:
        h_eff = h_max
        validity = ValidityCode.ABOVE_MAX_ALT
        note = f"Высота {height_m:.1f} м выше границы {h_max:.1f} м; расчёт выполнен по верхней границе (не отражает реальные условия)."
    else:
        h_eff = height_m
        validity = ValidityCode.OK
        note = "В пределах таблицы ГОСТ 4401-81."

    h_geopot = h_eff * consts.r_geopot / (h_eff + consts.r_geopot)

    # Определяем слой по h_eff
    layer_idx = len(_H_GEOM_TAB) - 2
    for i in range(len(_H_GEOM_TAB) - 1):
        if _H_GEOM_TAB[i] <= h_eff <= _H_GEOM_TAB[i + 1]:
            layer_idx = i
            break

    h_base = _H_GEOPOT_TAB[layer_idx]
    beta = _BETA_TAB[layer_idx]
    t_base = _T_TAB[layer_idx]
    p_base = _P_TAB[layer_idx]
    dh = h_geopot - h_base

    t = t_base + beta * dh + settings.dt_kelvin
    if h_geopot > 100_000.0:
        t = 1806.65 + settings.dt_kelvin

    if abs(beta) < 1e-15:
        p = p_base * math.exp(-consts.g0 * dh / (consts.r_specific * t_base))
    else:
        p = p_base * ((1.0 + beta * dh / t_base) ** (-consts.g0 / (consts.r_specific * beta)))

    ro = (p * consts.mu_0 / (consts.r_universal * max(t - settings.dt_kelvin, 1e-6))) * (
        1.0 + settings.dro_percent / 100.0
    )
    a, mu, nu, ka = _transport_props(t, ro, consts)

    return AtmosphereResult(
        p=p,
        t=t,
        ro=ro,
        a=a,
        mu=mu,
        nu=nu,
        ka=ka,
        validity=validity,
        note=note,
    )