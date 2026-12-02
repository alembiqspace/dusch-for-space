import math
import numpy as np
from constants_and_models import (
    CoordinateSystem,
    EarthFormMode,
    EarthGravityMode,
    EarthModel,
    EarthSettings,
    Launchpad,
)
from coordinates import (
    earth_radius,
    ecef_to_eci,
    ecef_to_geo,
    eci_to_launch,
    geo_to_ecef,
    launch_to_eci,
    transform_vector,
)


def _normal_gravity_somigliana(lat_geodetic: float) -> float:
    """Нормальное ускорение силы тяжести на поверхности эллипсоида [м/с^2]."""
    s2 = math.sin(lat_geodetic) ** 2
    s2_2 = math.sin(2.0 * lat_geodetic) ** 2
    return 9.780327 * (1.0 + 0.0053024 * s2 - 0.0000058 * s2_2)


def _zonal_gravity_eci(r_eci: np.ndarray, grav_mode: EarthGravityMode, model: EarthModel) -> np.ndarray:
    """
    Вычисляет вектор гравитационного ускорения (чистое тяготение без центробежной силы)
    в инерциальной СК (ECI) по моделям J2 или J4.
    """
    x, y, z = float(r_eci[0]), float(r_eci[1]), float(r_eci[2])
    r_norm = math.hypot(x, y, z)
    if r_norm == 0.0:
        raise ValueError("Радиус-вектор от центра Земли равен нулю (r = 0).")

    s_gc = z / r_norm
    s2 = s_gc ** 2

    k0 = -model.mu / (r_norm ** 3)
    k2 = 3.0 * model.b2 / (r_norm ** 5)

    coeff_xy = k0 + k2 * (2.5 * s2 - 0.5)
    coeff_z = k0 + k2 * (2.5 * s2 - 1.5)

    if grav_mode is EarthGravityMode.ZONAL_J4:
        s4 = s2 ** 2
        k4 = -5.0 * model.b4 / (r_norm ** 7)
        # Исправленный коэффициент при s2 в плоскости XY равен 21/4 (а не 25/4)
        coeff_xy += k4 * ((63.0 / 8.0) * s4 - (21.0 / 4.0) * s2 + 3.0 / 8.0)
        coeff_z += k4 * ((63.0 / 8.0) * s4 - (35.0 / 4.0) * s2 + 15.0 / 8.0)

    return np.array([coeff_xy * x, coeff_xy * y, coeff_z * z], dtype=float)


def compute_gravity(
    coords: np.ndarray,
    cs: CoordinateSystem,
    grav_mode: EarthGravityMode,
    form_mode: EarthFormMode = EarthFormMode.ELLIPSOIDAL,
    time_s: float = 0.0,
    launchpad: Launchpad = Launchpad(),
    model: EarthModel = EarthModel(),
    settings: EarthSettings = EarthSettings(),
) -> tuple[float | None, np.ndarray, float]:
    """
    Рассчитывает:
      - r_surface: радиус поверхности Земли под точкой [м] (или None, если задана чисто инерциальная точка)
      - g_xyz: вектор ускорения гравитации [м/с^2] в той же СК `cs`
      - g_magnitude: модуль вектора |g_xyz| [м/с^2]

    Примечание по СК:
      - Для GEO: ось Y направлена вертикально вверх, X — на север, Z — на восток.
      - Для ECEF, ECI, LAUNCH: вектор выдаётся строго в выбранной СК `cs`.
    """
    c = np.asarray(coords, dtype=float)
    if c.shape != (3,):
        raise ValueError("coords должен быть вектором из 3 элементов.")

    # Определяем геодезические координаты и радиус-вектор в ECEF/ECI
    if cs is CoordinateSystem.GEO:
        height, lat, lon = float(c[0]), float(c[1]), float(c[2])
        r_surface = earth_radius(lat, form_mode, model, settings.dr_meters)
        r_ecef = geo_to_ecef(height, lat, lon, model)
        r_eci = ecef_to_eci(r_ecef, time_s, model)
    elif cs is CoordinateSystem.ECEF:
        r_ecef = c
        height, lat, lon = ecef_to_geo(r_ecef, model)
        r_surface = earth_radius(lat, form_mode, model, settings.dr_meters)
        r_eci = ecef_to_eci(r_ecef, time_s, model)
    elif cs is CoordinateSystem.ECI:
        r_eci = c
        r_ecef = eci_to_ecef(r_eci, time_s, model)
        height, lat, lon = ecef_to_geo(r_ecef, model)
        r_surface = earth_radius(lat, form_mode, model, settings.dr_meters)
    elif cs is CoordinateSystem.LAUNCH:
        r_eci = launch_to_eci(c, launchpad)
        r_ecef = eci_to_ecef(r_eci, time_s, model)
        height, lat, lon = ecef_to_geo(r_ecef, model)
        r_surface = earth_radius(lat, form_mode, model, settings.dr_meters)
    else:
        raise ValueError(f"Неподдерживаемая СК: {cs}")

    # Вычисляем вектор гравитации в базовой локальной/инерциальной СК
    if grav_mode in (EarthGravityMode.UNIFORM_STANDARD, EarthGravityMode.UNIFORM_LATITUDE):
        g_val = (
            model.g0_standard
            if grav_mode is EarthGravityMode.UNIFORM_STANDARD
            else _normal_gravity_somigliana(lat)
        )
        # В локальной СК GEO: X - север, Y - вверх, Z - восток
        g_local_geo = np.array([0.0, -g_val, 0.0], dtype=float)
        if cs is CoordinateSystem.GEO:
            g_xyz = g_local_geo
        else:
            # Переводим локальный вертикальный вектор в ECI, затем в целевую СК `cs`
            s_fi, c_fi = math.sin(lat), math.cos(lat)
            s_la, c_la = math.sin(lon), math.cos(lon)
            e_north = np.array([-s_fi * c_la, -s_fi * s_la, c_fi], dtype=float)
            e_up = np.array([c_fi * c_la, c_fi * s_la, s_fi], dtype=float)
            e_east = np.array([-s_la, c_la, 0.0], dtype=float)
            g_eci = g_local_geo[0] * e_north + g_local_geo[1] * e_up + g_local_geo[2] * e_east
            g_xyz = transform_vector(g_eci, CoordinateSystem.ECI, cs, time_s, launchpad, model)

    elif grav_mode in (EarthGravityMode.NEWTON_STANDARD, EarthGravityMode.NEWTON_LATITUDE):
        if r_surface <= 0.0 or (r_surface + height) <= 0.0:
            raise ValueError("Для ньютоновской модели требуется R > 0 и R + H > 0.")
        g0 = (
            model.g0_standard
            if grav_mode is EarthGravityMode.NEWTON_STANDARD
            else _normal_gravity_somigliana(lat)
        )
        # Используем геометрическую высоту H (без ошибочного знака в геопотенциальной высоте)
        g_val = g0 * (r_surface / (r_surface + height)) ** 2
        g_local_geo = np.array([0.0, -g_val, 0.0], dtype=float)
        if cs is CoordinateSystem.GEO:
            g_xyz = g_local_geo
        else:
            s_fi, c_fi = math.sin(lat), math.cos(lat)
            s_la, c_la = math.sin(lon), math.cos(lon)
            e_north = np.array([-s_fi * c_la, -s_fi * s_la, c_fi], dtype=float)
            e_up = np.array([c_fi * c_la, c_fi * s_la, s_fi], dtype=float)
            e_east = np.array([-s_la, c_la, 0.0], dtype=float)
            g_eci = g_local_geo[0] * e_north + g_local_geo[1] * e_up + g_local_geo[2] * e_east
            g_xyz = transform_vector(g_eci, CoordinateSystem.ECI, cs, time_s, launchpad, model)

    elif grav_mode in (EarthGravityMode.ZONAL_J2, EarthGravityMode.ZONAL_J4):
        g_eci = _zonal_gravity_eci(r_eci, grav_mode, model)
        if cs is CoordinateSystem.ECI:
            g_xyz = g_eci
        elif cs is CoordinateSystem.GEO:
            s_fi, c_fi = math.sin(lat), math.cos(lat)
            s_la, c_la = math.sin(lon), math.cos(lon)
            e_north = np.array([-s_fi * c_la, -s_fi * s_la, c_fi], dtype=float)
            e_up = np.array([c_fi * c_la, c_fi * s_la, s_fi], dtype=float)
            e_east = np.array([-s_la, c_la, 0.0], dtype=float)
            g_xyz = np.array([
                float(np.dot(g_eci, e_north)),
                float(np.dot(g_eci, e_up)),
                float(np.dot(g_eci, e_east)),
            ], dtype=float)
        else:
            g_xyz = transform_vector(g_eci, CoordinateSystem.ECI, cs, time_s, launchpad, model)

    elif grav_mode is EarthGravityMode.SIKHARULIDZE_J2:
        r_dist = r_surface + height
        if r_surface <= 0.0 or r_dist <= 0.0:
            raise ValueError("Модель Сихарулидзе требует R > 0 и R + H > 0.")

        q = (model.omega ** 2) * (model.a ** 3) / model.mu
        r_av = model.a * (1.0 - model.alpha / 3.0)
        g_av = model.mu / (r_av ** 2)
        ratio2 = (r_av / r_dist) ** 2
        j_factor = model.alpha - q / 2.0

        s_fi = math.sin(lat)
        # Исправлена радиальная составляющая: множитель 3 перед sin^2(lat)
        g_r = -g_av * ratio2 * (1.0 + ratio2 * j_factor * (1.0 - 3.0 * s_fi ** 2))
        g_f = -g_av * (ratio2 ** 2) * j_factor * math.sin(2.0 * lat)

        e2 = model.e2
        dfi0 = e2 / (2.0 - e2) * math.sin(2.0 * launchpad.lat0)
        c_d, s_d = math.cos(dfi0), math.sin(dfi0)
        c_az, s_az = math.cos(launchpad.az0), math.sin(launchpad.az0)

        g_north = g_f * c_d - g_r * s_d
        g_launch = np.array([
            g_north * c_az,
            g_f * s_d + g_r * c_d,
            -g_north * s_az,
        ], dtype=float)

        if cs is CoordinateSystem.LAUNCH:
            g_xyz = g_launch
        elif cs is CoordinateSystem.GEO:
            g_xyz = np.array([g_north, g_f * s_d + g_r * c_d, -g_f * c_d * math.sin(launchpad.az0) + g_r * s_d * math.sin(launchpad.az0)], dtype=float)
            # Точнее перевести через ECI в локальный базис точки
            g_eci = launch_to_eci(g_launch, launchpad)
            s_fi_p, c_fi_p = math.sin(lat), math.cos(lat)
            s_la_p, c_la_p = math.sin(lon), math.cos(lon)
            e_north_p = np.array([-s_fi_p * c_la_p, -s_fi_p * s_la_p, c_fi_p], dtype=float)
            e_up_p = np.array([c_fi_p * c_la_p, c_fi_p * s_la_p, s_fi_p], dtype=float)
            e_east_p = np.array([-s_la_p, c_la_p, 0.0], dtype=float)
            g_xyz = np.array([
                float(np.dot(g_eci, e_north_p)),
                float(np.dot(g_eci, e_up_p)),
                float(np.dot(g_eci, e_east_p)),
            ], dtype=float)
        else:
            g_xyz = transform_vector(g_launch, CoordinateSystem.LAUNCH, cs, time_s, launchpad, model)

    else:
        raise ValueError(f"Неизвестная модель гравитации: {grav_mode}")

    g_xyz = g_xyz * (1.0 + settings.dg_percent / 100.0)
    g_magnitude = float(np.linalg.norm(g_xyz))
    return r_surface, g_xyz, g_magnitude