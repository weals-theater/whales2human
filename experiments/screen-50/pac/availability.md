# Допуск 13 кандидатов на данных Тихого океана и Маврикия

Проверены численность и доступность до прогнозирования. Входы
сверяются по SHA-256. Скачайте их отдельно и задайте `D` для
каталога исходных данных, `E` для каталога experiments в
[версии 9fd51e07](https://github.com/DenisSergeevitch/whales2human/tree/9fd51e07215717dc339d3bd649c5a0ab28373ac2/experiments).
В расчёте одной из меток уровня используется проверенная функция
из [sparring_level.py](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/experiments/sparring_level.py).

* [Hersh и соавторы, S02, версия 2](https://osf.io/download/9hwmj/?version=2), pacific_coda_data.csv.
* [Beguš, S03](https://osf.io/download/tgn2u/), codasp.galapagos.20260423.csv.
* [Berkenbaum и соавторы, S130](https://arxiv.org/pdf/2609.12593v1), сохранить как berkenbaum.pdf.

Проверено в Python 3.14.6 с NumPy 2.5.5, SciPy 1.18.1 и pypdf 7.4.2.

```sh
python3 -IB availability.py "$D/pacific_coda_data.csv" "$D/codasp.galapagos.20260423.csv" "$D/berkenbaum.pdf" "$E/sparring_level.py" > repeat.log
cmp availability.log repeat.log
```

Счётчик использует только критерии отбора, наличие продолжения и
доступные признаки. Временной порядок рядов архива не предполагается.
Время и уровень на Маврикии получены с изображений. Одна пара записана
за один день. Окна перекрываются, в каждом направлении одни срезы
могут использовать одинаковые события. Повторный анализ этих данных
не служит независимой проверкой поведения другого кашалота.
