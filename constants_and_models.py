from dataclasses import dataclass
from enum import Enum
import math


class CoordinateSystem(str, Enum):
    GEO = "geo"        # Геодезическая: H [м], широта lat [рад], долгота lon [рад]
    ECEF = "ecef"      # Земная связанная СК (вращается вместе с Землёй): [x, y, z] [м]
    ECI = "eci"        # Инерциальная геоцентрическая СК (на момент времени t): [x, y, z] [м]
    LAUNCH = "launch"  # Стартовая СК (привязана к точке пуска и азимуту Az0): [x, y, z] [м]


class EarthFormMode(str, Enum):
    FLAT = "flat"              # Плоская Земля (R = 0)
    SPHERICAL = "spherical"    # Сферическая Земля (R = r_sphere)
    ELLIPSOIDAL = "ellipsoidal"  # Эллипсоидальная Земля


class EarthGravityMode(str, Enum):
    UNIFORM_STANDARD = "uniform_standard"  # Постоянное g0
    UNIFORM_LATITUDE = "uniform_latitude"  # Постоянное g с учётом широты
    NEWTON_STANDARD = "newton_standard"    # Убывание ~ 1/(R+H)^2 от g0
    NEWTON_LATITUDE = "newton_latitude"    # Убывание ~ 1/(R+H)^2 от g(lat)
    ZONAL_J2 = "zonal_j2"                  # Гармоника J2 в инерциальном поле
    ZONAL_J4 = "zonal_j4"                  # Гармоники J2 + J4 в инерциальном поле
    SIKHARULIDZE_J2 = "sikharulidze_j2"    # Модель Сихарулидзе с J2


class AirMode(str, Enum):
    STANDARD_SEA_LEVEL = "sea_level"  # Упрощённые стандартные условия на уровне моря
    GOST_4401_81 = "gost_4401_81"     # Стандартная атмосфера по ГОСТ 4401-81


class ValidityCode(str, Enum):
    OK = "OK"                      # В пределах допустимого диапазона модели
    BELOW_MIN_ALT = "BELOW_MIN_ALT"  # Ниже нижней границы таблицы (H < -2000 м), зажато по нижней границе
    ABOVE_MAX_ALT = "ABOVE_MAX_ALT"  # Выше верхней границы таблицы (H > 250000 м), зажато по верхней границе


@dataclass(frozen=True)
class EarthModel:
    omega: float = 7.292115e-5          # Угловая скорость вращения Земли [рад/с]
    a: float = 6_378_137.0              # Большая полуось эллипсоида [м]
    r_sphere: float = 6_371_000.0       # Радиус сферической Земли [м]
    alpha: float = 1.0 / 298.257223563  # Сжатие Земли: (a - b) / a [1]
    mu: float = 3.986004418e14          # Гравитационный параметр GM [м^3/с^2]
    b2: float = 1.75552e25              # Коэффициент 2-й зональной гармоники [м^5/с^2]
    b4: float = 1.564e36                # Коэффициент 4-й зональной гармоники [м^7/с^2]
    g0_standard: float = 9.80665        # Стандартное ускорение свободного падения [м/с^2]

    @property
    def e2(self) -> float:
        """Квадрат первого эксцентриситета e^2 = 2*alpha - alpha^2."""
        return self.alpha * (2.0 - self.alpha)


@dataclass(frozen=True)
class Launchpad:
    lat0: float = 0.0  # Геодезическая широта точки старта [рад]
    lon0: float = 0.0  # Геодезическая долгота точки старта [рад]
    az0: float = 0.0   # Начальный азимут пуска [рад]


@dataclass(frozen=True)
class EarthSettings:
    dg_percent: float = 0.0  # Поправка к ускорению гравитации [%]
    dr_meters: float = 0.0   # Поправка к радиусу Земли [м]


@dataclass(frozen=True)
class AirConstants:
    r_specific: float = 287.05287   # Удельная газовая постоянная воздуха [Дж/(кг*К)]
    r_universal: float = 8314.32    # Универсальная газовая постоянная [Дж/(кмоль*К)]
    g0: float = 9.80665             # Стандартное ускорение свободного падения [м/с^2]
    mu_0: float = 28.964420         # Молярная масса воздуха на уровне моря [кг/кмоль]
    r_geopot: float = 6_356_767.0   # Радиус для пересчёта в геопотенциальную высоту [м]


@dataclass(frozen=True)
class AirSettings:
    dt_kelvin: float = 0.0   # Поправка к температуре dT [K]
    dro_percent: float = 0.0 # Поправка к плотности dro [%]


@dataclass(frozen=True)
class AtmosphereResult:
    p: float               # Давление [Па]
    t: float               # Температура [К]
    ro: float              # Плотность [кг/м^3]
    a: float               # Скорость звука [м/с]
    mu: float              # Динамическая вязкость [Па*с]
    nu: float              # Кинематическая вязкость [м^2/с]
    ka: float              # Теплопроводность [Вт/(м*К)]
    validity: ValidityCode # Код валидности расчёта
    note: str              # Пояснение статуса