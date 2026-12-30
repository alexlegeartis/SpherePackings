"""Reconcile both unrestricted tables and export the research shortlist."""
import csv
from fractions import Fraction as Q
import io
import sys

from targets import HERE, RESEARCH, dens, gain, require, rows

sys.path.insert(0, str(RESEARCH / "lower_bounds_1_96_20261122"))
from verify_table import build_candidates


def plan(n):
    if n in [1, 2, 3, 4, 8, 24]:
        return "оптимум по каталогу", "Нижняя и верхняя оценки совпадают"
    if n in [5, 6, 7, 9, 10, 12, 13, 15, 16, 17, 18]:
        return "дальний поиск", "Нет проверенного пути к 1% в этом обзоре"
    if n == 11:
        return "резерв", "Иной поперечный код для слоёв Витта"
    if n == 14:
        return "сменить модель", "Новая геометрия слоёв или новые горизонтальные фазы"
    if 19 <= n <= 23:
        return "дальний поиск", "Перестроить проекцию решётки Лича или менять сами слои"
    if n == 26:
        return "сменить модель", "Иной набор контактов восьми сдвигов или больше сдвигов"
    if n in [25, 27, 28, 32]:
        return "дальний поиск", "Новый код склейки или другая базовая решётка"
    if n in [29, 30, 31]:
        return "резерв", "Менять одновременно код Варди и периоды сдвигов"
    if n in [33, 35]:
        return "сменить модель", "Выход за проверенные пары слоёв D5 или D7"
    if n in [34, 36, 37, 38]:
        return "резерв", "Иной код склейки блоков E7 и совместный выбор внешней метрики"
    if n == 39:
        return "резерв", "Первый набор наклонов, 16 масок, нужно 5814 позиций"
    if 40 <= n <= 45:
        return "дальний поиск", "Новые наборы нормалей и сдвигов в сечениях P48"
    if n in [46, 47]:
        return "сменить модель", "Для стандартной проекции симплекса по одному минимуму запаса 1% нет"
    if n in [48, 72, 80, 92]:
        return "дальний поиск", "Базовая решётка, полезнее исследовать сечения и расширения"
    if 49 <= n <= 52:
        return "первая очередь", "Один вещественный сдвиг P48n и проверка коротких векторов"
    if 53 <= n <= 64:
        return "первая очередь", "Общая конструкция BW, цель 1035 меток вместо 1024"
    if n in [65, 66, 67]:
        return "резерв", "После замены кода BW заново проверить раскраску нормальных слоёв"
    if 68 <= n <= 70:
        return "резерв", "Изменить конфигурацию проецируемых слоёв Γ72"
    if n in [71, 79, 90, 91]:
        return "сменить модель", "Запаса 1% нет в проверенной формуле потерь для одного симплекса"
    if 73 <= n <= 77:
        return "резерв", "Сдвиги вне известных фаз Γ72 или новые поперечные решётки"
    if n == 78:
        return "резерв", "Разреженное E6*, проба периода 3, минимум 553 позиции из 729"
    if n in [81, 82]:
        return "резерв", "Искать более глубокий сдвиг MW80, проверить следующие оболочки"
    if n == 83:
        return "первая очередь", "Совместно менять три сдвига MW80 и матрицу Грама ранга 3"
    if n in [84, 85]:
        return "резерв", "Равномерное продолжение найденной глубины MW80 не даёт 1%"
    if 86 <= n <= 89:
        return "высокий риск", "Смешать нормы в MW92, разрешить асимметрию, искать зависимости"
    if 93 <= n <= 96:
        return "сменить модель", "Выход из проверенной плоскости MW92 или неполные слои"
    raise ValueError(n)


def build():
    choices = build_candidates()
    require(set(choices) == set(rows) == set(range(1, 97)), "catalog range")
    with (RESEARCH.parent / "records/upper.csv").open() as f:
        upper = {int(r["dimension"]): r for r in csv.DictReader(f)}
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(["n", "project_credit", "reference", "occupied_lower", "occupied_upper",
                "center_squared_reference", "center_squared_times_1.01_squared", "priority", "experiment"])
    for n in range(1, 97):
        require(dens[n] == max(v[0] for v in choices[n]), "disagreement in dimension "+str(n))
        r = rows[n]
        low, high = r["occupied_lower"], upper[n]["occupied_upper"]
        require(Q(low) <= Q(high), "upper bound")
        w.writerow([n, int("Kravatskiy" in r["credit_or_inputs"]), r["method"], low, high,
                    str(dens[n]), str(gain**2*dens[n]), *plan(n)])
    return out.getvalue()


if __name__ == "__main__":
    result = build()
    path = HERE / "dimensions.csv"
    if sys.argv[1:] == ["--write"]:
        path.write_text(result)
    require(path.read_text() == result, "dimensions.csv changed")
    print("Both unrestricted lower-bound series agree in dimensions 1 to 96.")
