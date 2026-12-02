import math
import numpy as np
from atmosphere import compute_atmosphere
from constants_and_models import (
    AirMode,
    AirSettings,
    CoordinateSystem,
    EarthFormMode,
    EarthGravityMode,
    EarthSettings,
    Launchpad,
)
from gravity import compute_gravity


def _ask_float(prompt: str, default: float) -> float:
    while True:
        raw = input(f"{prompt} [{default}]: ").strip().replace(",", ".")
        if raw == "":
            return default
        try:
            return float(raw)
        except ValueError:
            print("  Введите число (например, 10000 или 45.92).")


def _ask_choice(title: str, mapping: dict[str, object], default_key: str) -> object:
    print(f"\n{title}:")
    for k, v in mapping.items():
        mark = " [по умолчанию]" if k == default_key else ""
        print(f"  {k}: {v}{mark}")
    while True:
        raw = input(f"Выбор [{default_key}]: ").strip()
        if raw == "":
            return mapping[default_key]
        if raw in mapping:
            return mapping[raw]
        print(f"  Доступные варианты: {', '.join(mapping.keys())}")


def run_interactive() -> None:
    print("=== Интерактивный расчёт координат, гравитации и атмосферы ===")

    cs: CoordinateSystem = _ask_choice(
        "Выберите систему координат",
        {
            "1": CoordinateSystem.GEO,
            "2": CoordinateSystem.ECEF,
            "3": CoordinateSystem.ECI,
            "4": CoordinateSystem.LAUNCH,
        },
        default_key="1",
    )

    # Ввод координат под выбранную СК
    if cs is CoordinateSystem.GEO:
        height_m = _ask_float("Высота H [м]", 10_000.0)
        lat = math.radians(_ask_float("Широта lat [град]", 45.92))
        lon = math.radians(_ask_float("Долгота lon [град]", 63.34))
        coords = np.array([height_m, lat, lon], dtype=float)
    elif cs in (CoordinateSystem.ECEF, CoordinateSystem.ECI):
        x = _ask_float("Координата X [м]", 4_400_000.0)
        y = _ask_float("Координата Y [м]", 4_400_000.0)
        z = _ask_float("Координата Z [м]", 4_500_000.0)
        coords = np.array([x, y, z], dtype=float)
        # Для атмосферы нужна высота над поверхностью — при необходимости уточняем
        height_m = _ask_float("Высота H для расчёта атмосферы [м]", 10_000.0)
    else:  # CoordinateSystem.LAUNCH
        x = _ask_float("Координата X (вдоль азимута) [м]", 5_000.0)
        y = _ask_float("Координата Y (вверх) [м]", 10_000.0)
        z = _ask_float("Координата Z (вправо) [м]", 0.0)
        coords = np.array([x, y, z], dtype=float)
        height_m = y

    form_mode: EarthFormMode = _ask_choice(
        "Выберите модель формы Земли",
        {
            "1": EarthFormMode.ELLIPSOIDAL,
            "2": EarthFormMode.SPHERICAL,
            "3": EarthFormMode.FLAT,
        },
        default_key="1",
    )

    grav_mode: EarthGravityMode = _ask_choice(
        "Выберите модель гравитации",
        {
            "1": EarthGravityMode.ZONAL_J4,
            "2": EarthGravityMode.ZONAL_J2,
            "3": EarthGravityMode.SIKHARULIDZE_J2,
            "4": EarthGravityMode.NEWTON_LATITUDE,
            "5": EarthGravityMode.NEWTON_STANDARD,
            "6": EarthGravityMode.UNIFORM_LATITUDE,
            "7": EarthGravityMode.UNIFORM_STANDARD,
        },
        default_key="1",
    )

    time_s = _ask_float("Время от старта t [с]", 0.0)

    need_launchpad = (cs is CoordinateSystem.LAUNCH) or (
        grav_mode is EarthGravityMode.SIKHARULIDZE_J2
    )
    if need_launchpad:
        lat0 = math.radians(_ask_float("Широта старта lat0 [град]", 45.92))
        lon0 = math.radians(_ask_float("Долгота старта lon0 [град]", 63.34))
        az0 = math.radians(_ask_float("Азимут пуска az0 [град]", 65.0))
        launchpad = Launchpad(lat0=lat0, lon0=lon0, az0=az0)
    else:
        launchpad = Launchpad()

    dg_percent = _ask_float("Поправка к гравитации dg [%]", 0.0)
    dr_meters = _ask_float("Поправка к радиусу Земли dr [м]", 0.0)

    air_mode: AirMode = _ask_choice(
        "Выберите модель атмосферы",
        {
            "1": AirMode.GOST_4401_81,
            "2": AirMode.STANDARD_SEA_LEVEL,
        },
        default_key="1",
    )
    dt_kelvin = _ask_float("Поправка к температуре dT [K]", 0.0)
    dro_percent = _ask_float("Поправка к плотности dro [%]", 0.0)

    r_surface, g_xyz, g_mag = compute_gravity(
        coords=coords,
        cs=cs,
        grav_mode=grav_mode,
        form_mode=form_mode,
        time_s=time_s,
        launchpad=launchpad,
        settings=EarthSettings(dg_percent=dg_percent, dr_meters=dr_meters),
    )

    atm = compute_atmosphere(
        height_m=height_m,
        mode=air_mode,
        settings=AirSettings(dt_kelvin=dt_kelvin, dro_percent=dro_percent),
    )

    print("\n=== Результаты расчёта ===")
    print(f"Система координат:       {cs.value}")
    if r_surface is not None:
        print(f"Радиус Земли R:          {r_surface:,.3f} м")
    print(f"Вектор гравитации g_xyz: [{g_xyz[0]:.6f}, {g_xyz[1]:.6f}, {g_xyz[2]:.6f}] м/с²")
    print(f"Величина гравитации |g|: {g_mag:.6f} м/с²")

    print("\n--- Атмосфера ---")
    print(f"Статус / валидность:     {atm.validity.value} — {atm.note}")
    print(f"Давление p:              {atm.p:.4f} Па")
    print(f"Температура T:           {atm.t:.3f} К")
    print(f"Плотность ro:            {atm.ro:.6f} кг/м³")
    print(f"Скорость звука a:        {atm.a:.3f} м/с")
    print(f"Динам. вязкость mu:      {atm.mu:.6e} Па·с")
    print(f"Кинем. вязкость nu:      {atm.nu:.6e} м²/с")
    print(f"Теплопроводность ka:     {atm.ka:.6e} Вт/(м·К)")


if __name__ == "__main__":
    run_interactive()