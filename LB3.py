
import numpy
import matplotlib.pyplot as plt
import math


FCH = [1]
F1H = [1]
FH = [1]

FCE = [1]
F1E = [1]
FE = [1]

steps = [0]

SGP1 = 0
SGP2 = 0
fS1 = 0
fS2 = 0

max_x_FH = []
max_y_FH = []
max_x_FE = []
max_y_FE = []

min_x_FH = []
min_y_FH = []
min_x_FE = []
min_y_FE = []


# Исходные данные по вариантам

lambd = [2.5, 2.6, 2.7, 2.8, 2.9, 3.0, 3.1, 3.2, 3.3, 3.4,
         3.5, 3.6, 3.7, 3.0, 3.0, 2.8, 2.8, 3.1, 3.1, 3.6,
         3.4, 2.5, 3.2, 3.0, 3.0]

ap = [10, 11, 12, 13, 14, 12, 11, 13, 12, 13,
      14, 15, 16, 10, 12, 14, 10, 10, 10, 12,
      14, 10, 12, 14, 10]

bp = [10, 11, 12, 13, 14, 12, 11, 13, 12, 13,
      14, 15, 16, 12, 14, 16, 14, 16, 16, 16,
      16, 14, 16, 16, 16]

variant = 1

print(f"Довжина хвилі λ = {lambd[variant-1]:.2f} (см)")
print(f"Розмір розкриву ap = {ap[variant-1]:.0f} (см)")
print(f"Розмір розкриву bp = {bp[variant-1]:.0f} (см)")

qH = ap[variant-1] / lambd[variant-1]
qE = bp[variant-1] / lambd[variant-1]

print(f"ap / λ = {qH:.2f}")
print(f"bp / λ = {qE:.2f}")


# Расчет диаграмм направленности

for teta in numpy.arange(0.01, numpy.pi / 2, 0.00001):

    # Диаграмма в H-плоскости

    xH = (2 * ap[variant-1] / lambd[variant-1]) * numpy.sin(teta)

    denominator_H = 1 - xH ** 2

    numerator_H = numpy.cos(
        numpy.pi * ap[variant-1] / lambd[variant-1] * numpy.sin(teta)
    )

    if abs(denominator_H) < 0.001:
        mn1 = numpy.pi / 4
    else:
        mn1 = abs(numerator_H / denominator_H)

    mn2 = (1 + numpy.cos(teta)) / 2

    mn3 = mn1 * mn2

    FCH += [mn1]
    F1H += [mn2]
    FH += [mn3]

    # Диаграмма в E-плоскости

    xE = numpy.pi * bp[variant-1] / lambd[variant-1] * numpy.sin(teta)

    mn4 = abs(numpy.sin(xE) / xE)

    mn5 = (1 + numpy.cos(teta)) / 2

    mn6 = mn4 * mn5

    FCE += [mn4]
    F1E += [mn5]
    FE += [mn6]

    # Уровень половинной мощности

    if 0.707 < mn3 < 0.708:
        SGP1 = 2 * math.degrees(teta)
        fS1 = mn3

    if 0.707 < mn6 < 0.708:
        SGP2 = 2 * math.degrees(teta)
        fS2 = mn6

    steps += [math.degrees(teta)]


# Добавляем точку 90 градусов

teta = numpy.pi / 2

mn2 = (1 + numpy.cos(teta)) / 2

mn1 = abs(
    numpy.cos(numpy.pi * ap[variant-1] / lambd[variant-1]) /
    (1 - (2 * ap[variant-1] / lambd[variant-1]) ** 2)
)

mn3 = mn1 * mn2

xE = numpy.pi * bp[variant-1] / lambd[variant-1]

mn4 = abs(numpy.sin(xE) / xE)

mn5 = (1 + numpy.cos(teta)) / 2

mn6 = mn4 * mn5

FCH += [mn1]
F1H += [mn2]
FH += [mn3]

FCE += [mn4]
F1E += [mn5]
FE += [mn6]

steps += [90]


# Поиск максимумов и минимумов

for i in range(1, len(FH) - 1):

    if FH[i] > FH[i - 1] and FH[i] > FH[i + 1]:

        max_x_FH.append(steps[i])
        max_y_FH.append(FH[i])

    if FE[i] > FE[i - 1] and FE[i] > FE[i + 1]:

        max_x_FE.append(steps[i])
        max_y_FE.append(FE[i])

    if FH[i] < FH[i - 1] and FH[i] < FH[i + 1]:

        min_x_FH.append(steps[i])
        min_y_FH.append(FH[i])

    if FE[i] < FE[i - 1] and FE[i] < FE[i + 1]:

        min_x_FE.append(steps[i])
        min_y_FE.append(FE[i])


# Нуль E-плоскости при 90 градусах

if FE[-1] < 0.000001:

    min_x_FE.append(90)
    min_y_FE.append(FE[-1])


# Вывод ширины главных лепестков

print("Ширина головної пелюстки в площині H = "
      + str(round(SGP1, 2)) + '°')

print("Ширина головної пелюстки в площині E = "
      + str(round(SGP2, 2)) + '°')


# Таблица результатов

len_value = [len(max_x_FH), len(max_x_FE),
             len(min_x_FH), len(min_x_FE)]

print("Табл. 1 - Аналіз ДС пірамідального рупора в площинах H та E")

print("----------------------------------------------------------------")

print("| № | θminH | FH min | θminE | FE min | θmaxH | FH max | θmaxE | FE max |")

for i in range(0, max(len_value)):

    v1 = f"{i + 1:.0f}"

    v2 = f"{min_x_FH[i]:.2f}" if i < len_value[2] else "  -  "
    h2 = f"{min_y_FH[i]:.4f}" if i < len_value[2] else "  -  "

    v3 = f"{min_x_FE[i]:.2f}" if i < len_value[3] else "  -  "
    h3 = f"{min_y_FE[i]:.4f}" if i < len_value[3] else "  -  "

    v4 = f"{max_x_FH[i]:.2f}" if i < len_value[0] else "  -  "
    h4 = f"{max_y_FH[i]:.4f}" if i < len_value[0] else "  -  "

    v5 = f"{max_x_FE[i]:.2f}" if i < len_value[1] else "  -  "
    h5 = f"{max_y_FE[i]:.4f}" if i < len_value[1] else "  -  "

    print(f"| {v1} | {v2} | {h2} | {v3} | {h3} | {v4} | {h4} | {v5} | {h5} |")

print("----------------------------------------------------------------")


# Линейный график диаграмм направленности

fig, ax = plt.subplots(figsize=(20/2.54, 12/2.54))

ax.plot(steps, FH, linewidth=0.8,
        color="blue", label="$F_H(θ)$")

ax.plot(steps, FE, linewidth=0.8,
        color="red", label="$F_E(θ)$")

ax.axhline(0.707, color="green", linestyle="--",
           linewidth=0.6, label="Рівень 0.707")

ax.plot(SGP1/2, fS1, 'bo', markersize=4,
        label="Рівень половинної потужності H")

ax.plot(SGP2/2, fS2, 'ro', markersize=4,
        label="Рівень половинної потужності E")

ax.plot([SGP1/2, SGP1/2], [0, fS1],
        'b--', linewidth=0.5)

ax.plot([SGP2/2, SGP2/2], [0, fS2],
        'r--', linewidth=0.5)


# Максимумы и минимумы

ax.plot(max_x_FH, max_y_FH, "o",
        markersize=4, color="black", label="$\\theta_{max}$ H")

ax.plot(max_x_FE, max_y_FE, "o",
        markersize=4, color="grey", label="$\\theta_{max}$ E")

ax.plot(min_x_FH, min_y_FH, "v",
        markersize=4, color="blue", label="$\\theta_{min}$ H")

ax.plot(min_x_FE, min_y_FE, "v",
        markersize=4, color="red", label="$\\theta_{min}$ E")


# Подписи первых боковых максимумов

if len(max_x_FH) > 0:

    plt.annotate(f'H: {max_x_FH[0]:.2f}°, {max_y_FH[0]:.3f}',
                 xy=(max_x_FH[0], max_y_FH[0]),
                 xytext=(max_x_FH[0] + 5, max_y_FH[0] + 0.10),
                 arrowprops=dict(arrowstyle='->', color='black'),
                 fontsize=7)

if len(max_x_FE) > 0:

    plt.annotate(f'E: {max_x_FE[0]:.2f}°, {max_y_FE[0]:.3f}',
                 xy=(max_x_FE[0], max_y_FE[0]),
                 xytext=(max_x_FE[0] + 5, max_y_FE[0] + 0.09),
                 arrowprops=dict(arrowstyle='->', color='black'),
                 fontsize=7)


ax.set_xlabel('θ, градусы', fontsize=10)

ax.set_ylabel('Нормированная амплитуда', fontsize=10)

plt.xticks(numpy.arange(0, 91, 5), fontsize=7)

plt.yticks(numpy.arange(0, 1.1, 0.1), fontsize=7)

plt.ylim(-0.01, 1.05)

plt.xlim(0, 90)

plt.legend(loc="upper right", fontsize=6)

plt.grid(which='both', linestyle='--', linewidth=0.2, color='gray')

fig.savefig("DS_linear_LB3_variant_1.png", dpi=600)

plt.show()


# Радиальная (полярная) диаграмма направленности

fig2 = plt.figure(figsize=(20/2.54, 12/2.54))

ax = fig2.add_subplot(111, projection='polar')

theta_rad = numpy.radians(steps)

ax.plot(theta_rad, FH, linewidth=0.8,
        color="blue", label="$F_H(θ)$")

ax.plot(theta_rad, FE, linewidth=0.8,
        color="red", label="$F_E(θ)$")


# Отражение диаграмм относительно оси антенны

theta_rad_mirror = -theta_rad

ax.plot(theta_rad_mirror, FH, linewidth=0.8,
        color="blue", alpha=0.8)

ax.plot(theta_rad_mirror, FE, linewidth=0.8,
        color="red", alpha=0.8)


# Максимумы

max_x_FH_rad = numpy.radians(max_x_FH)

max_x_FE_rad = numpy.radians(max_x_FE)

ax.scatter(max_x_FH_rad, max_y_FH,
           color="black", s=18, label="Макс. H")

ax.scatter(max_x_FE_rad, max_y_FE,
           color="grey", s=18, label="Макс. E")

ax.scatter(-max_x_FH_rad, max_y_FH,
           color="black", s=18)

ax.scatter(-max_x_FE_rad, max_y_FE,
           color="grey", s=18)


# Нули

min_x_FH_rad = numpy.radians(min_x_FH)

min_x_FE_rad = numpy.radians(min_x_FE)

ax.scatter(min_x_FH_rad, min_y_FH,
           color="blue", marker="v", s=18, label="Нулі H")

ax.scatter(min_x_FE_rad, min_y_FE,
           color="red", marker="v", s=18, label="Нулі E")

ax.scatter(-min_x_FH_rad, min_y_FH,
           color="blue", marker="v", s=18)

ax.scatter(-min_x_FE_rad, min_y_FE,
           color="red", marker="v", s=18)


# Уровень половинной мощности

ax.scatter([numpy.radians(SGP1/2), -numpy.radians(SGP1/2)],
           [0.707, 0.707],
           color="blue", s=22, label="Рівень 0.707 H")

ax.scatter([numpy.radians(SGP2/2), -numpy.radians(SGP2/2)],
           [0.707, 0.707],
           color="red", s=22, label="Рівень 0.707 E")


ax.set_theta_zero_location("N")

ax.set_theta_direction(-1)

ax.set_thetamin(-90)

ax.set_thetamax(90)

ax.set_thetagrids(range(-90, 91, 10))

ax.set_title("Радіальні діаграми спрямованості рупора H та E",
             fontsize=12)

ax.set_rlabel_position(90)

ax.grid(True, linestyle='--', linewidth=0.3)

for label in ax.get_xticklabels():

    label.set_fontsize(7)

ax.legend(loc="lower center",
          bbox_to_anchor=(0.5, -0.15),
          ncol=3, fontsize=7)

fig2.subplots_adjust(bottom=0.22)

fig2.savefig("DS_polar_LB3_variant_1.png", dpi=600)

plt.show()
