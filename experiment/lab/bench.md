# Switching experiment · 32 pairs

[Русская методика](README.md) · [Study](../../index.html#labtest) · [Analysis script](bench.py) · [Synthetic controls](synthetic.json)

**Design only. No laboratory measurements.** The apparatus would test the sign of a displacement after timed release. It cannot implement the transverse gravitational equation, establish the radius bound in nature or test the creation of a universe.

## Before collecting data

1. Fix the coordinate sign, scale X₀, angular frequency ω₀ and time origin. Use the dimensionless variables z = ω₀t and y = X/X₀. Velocity is measured in X₀ω₀. Prepare y(0) = 1 and y′(0) = 0.01. The ideal model has y″ = −y up to the release s and y″ = 0 afterwards. At Z = 2 the predicted readings are +0.052037 for s = 0.60 and −0.056256 for s = 0.70.
2. Independently establish the bounds below through calibration. Check nonlinearity, drift, timing correlations, switching transients and the sign of the readout. Document all calibration uncertainties. Use the full uncertainty intervals to assess the tolerances. Keep calibration and pilot runs separate from the 64 test runs.
3. Pre-register a fresh seed, the acquisition and calibration procedure, the tolerances, the analysis script version, the noise model and the stopping rule. Keep all raw traces, including failures. Use one pair of runs for each of 32 blocks. Randomize order within each pair. Hide terminal readings during quality checks.
4. Proceed only if independent, zero-mean Gaussian readout errors with standard deviation at most 0.02 are defensible. Calibration must also show that the errors are independent of the quality checks. A sample standard deviation alone cannot certify this upper bound. If drift, exclusions, correlation or missed tolerances invalidate the design, preserve all records and revise the protocol before a new series.

## File format and decision rule

Run the commands from this directory with Python 3. The example seed is for rehearsal. The first command creates a new empty form. Replace the example seed in both commands before acquisition. Retain a copy of the original schedule.

~~~sh
python3 -B bench.py plan run.csv --seed 20261215
python3 -B bench.py score run.csv --seed 20261215 --calibrated
~~~

| Fields | Unit or permitted interval |
|---|---|
| pair, order, release | Fixed by the plan. Preserve row order and the assigned 0.60 or 0.70. |
| y0, p0 | Initial coordinate 1 ± 0.005 and velocity 0.010 ± 0.002 |
| k, gamma | Frequency ratio 1 ± 0.003 and damping in [0, 0.005] in y″ + 2γy′ + k²y = e during trapping |
| s, Z | Actual release within ±0.009 of assignment, actual read time 2 ± 0.005. Independently bound absolute bias and jitter by 0.003 and 0.006 for s, 0.002 and 0.003 for Z. |
| gain, zero | Detector gain 1 ± 0.01 and offset 0 ± 0.005 |
| integrated_abs_residual | Upper bound on ∫ (Z−t) ‖e(t)‖ dt over 0 ≤ t ≤ Z, at most 0.004020025. Include finite switching and residual forces. |
| y_read | One signed, dimensionless final reading. Use the fixed calibration without fitting the terminal data. |

Use a dot for decimal fractions. The flag confirms that the laboratory has checked calibration, uncertainties, force bounds and noise assumptions separately. The script can test the entered numbers and assigned order only. The input file hash identifies the scored data.

With c = 2 × 0.02/√32, require mean(0.60) > c and mean(0.70) < −c. Equality or failure of either test is inconclusive. Never select on signs, replace runs or repeat until a positive outcome. The two one-sided confidence limits cover both signed means simultaneously with probability at least 1 − 2Φ(−2) ≈ 0.9545 under the assumed noise model. This is a coverage bound, separate from statistical power.

## Synthetic rehearsal

Run `python3 -B dry_run.py` to reproduce [the recorded numerical controls](synthetic.json). A separate RK4 integrator used 256 steps per phase and tested 64 corners per mode. The smallest signed margins after applying the residual, gain and zero bounds were 0.020468367 and 0.016828759. The analytical monotonicity argument is in the [derivation](README.md). Corners alone cannot establish uniform bounds.

For each row below, 200,000 independent pairs of Gaussian sample means were generated with standard errors 0.02/√32. Here m = 0.016828 and the second mean is sign-reversed. The exact probability is Φ(a√32/0.02 − 2) Φ(b√32/0.02 − 2) for signed means a and b under this noise model.

| Signed means | Passed | Simulated | Exact, rounded |
|---|---:|---:|---:|
| m, m | 198,856 | 99.428% | 99.4223% |
| 0, m | 4,543 | 2.2715% | 2.2684% |
| 0, 0 | 97 | 0.0485% | 0.0518% |

The last row is one specific null scenario. When only one mean is zero and the other is well separated, the false decision probability can approach Φ(−2) ≈ 2.28%. The rehearsal tests software and a chosen noise model. No device performance has been inferred.

## Передача в лабораторию

[Полные допуски и вывод](README.md) · [Сайт](../../index.ru.html#labtest) · [Код проверки](dry_run.py)

До основной серии независимо измерьте частоту, затухание, смещения и джиттер времён, ноль, усиление и шум датчика. Включите неопределённости калибровки и конечную длительность выключения. Подтвердите допуски по всему интервалу неопределённости и заранее зафиксируйте протокол. Необходимы независимые гауссовы ошибки с нулевым средним и σ ≤ 0,02.

Команда `plan` создаёт таблицу из 32 случайно упорядоченных пар. Для реального опыта заранее выберите своё значение `--seed` и сохраните исходный план. Каждую траекторию записывайте целиком. До оценки пригодности скройте конечные показания. Вносите числа с десятичной точкой. Поля `s` и `Z` задают фактические моменты выключения и чтения, `integrated_abs_residual` — верхнюю границу взвешенного остаточного ускорения, `y_read` — измеренную координату со знаком. Флаг `--calibrated` означает, что лаборатория отдельно проверила предпосылки. При нарушении допусков сохраните все данные и пересмотрите план. Исключать запуски по результату нельзя.

Команда `score` проверяет число строк, порядок, числовые допуски и два строгих порога. Если среднее при 0,60 выше 0,04/√32, а при 0,70 ниже −0,04/√32, знаки различены. Иначе результат неопределён. Синтетическая проверка даёт 99,428% успеха при двух минимальных запасах. Если только одно среднее равно нулю, частота ложного вывода может достигать примерно 2,28%. Установка проверит механику переключения. Поперечное уравнение гравитации в этом опыте отсутствует.
