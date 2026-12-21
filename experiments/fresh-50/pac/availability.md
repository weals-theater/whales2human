# Допуск 13 кандидатов на данных Тихого океана и Маврикия

Проверены численность и доступность до прогнозирования. Входы
сверяются по SHA-256. Скачайте их отдельно и задайте `D` для
каталога исходных данных, `E` для каталога experiments в
[версии 9fd51e07](https://github.com/DenisSergeevitch/whales2human/tree/9fd51e07215717dc339d3bd649c5a0ab28373ac2/experiments).
Координаты времён с графиков считывает проверенная функция
из [sparring_level.py](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/experiments/sparring_level.py).

* [Hersh и соавторы, S02, версия 2](https://osf.io/download/9hwmj/?version=2), pacific_coda_data.csv.
* [Beguš, S03](https://osf.io/download/tgn2u/), codasp.galapagos.20260423.csv.
* [Berkenbaum и соавторы, S130](https://arxiv.org/pdf/2609.12593v1), сохранить как berkenbaum.pdf.

* Из [набора №686](https://github.com/DenisSergeevitch/whales2human/pull/686) взять
  [daily.csv](https://raw.githubusercontent.com/yes-i-like-pina-coladas/whales2human/6046f5fc302c128873c1189b148fdee32a62f35c/experiments/galapagos-ocean/context/daily.csv) и
  [social_pairs.csv](https://raw.githubusercontent.com/yes-i-like-pina-coladas/whales2human/6046f5fc302c128873c1189b148fdee32a62f35c/experiments/galapagos-ocean/context/social_pairs.csv).
  Сохранить в `$D/context` без изменения перевода строк.
  [Источники и условия](https://github.com/yes-i-like-pina-coladas/whales2human/blob/6046f5fc302c128873c1189b148fdee32a62f35c/experiments/galapagos-ocean/context/SOURCES.md).
  Для фото использована [поправка Whitehead, Clarke и Eguiguren](https://doi.org/10.1371/journal.pone.0353342).
  Данные о ветре получены из [ERA5](https://doi.org/10.24381/cds.adbb2d47) через [Open-Meteo](https://open-meteo.com/en/docs/historical-weather-api).
  Contains modified Copernicus Climate Change Service information (2026).

Проверено в Python 3.14.6 с NumPy 2.5.5, SciPy 1.18.1 и pypdf 7.4.2.

```sh
python3 -IB availability.py "$D/pacific_coda_data.csv" "$D/codasp.galapagos.20260423.csv" "$D/berkenbaum.pdf" "$E/sparring_level.py" "$D/context" > repeat.log
cmp availability.log repeat.log
```

Счётчик использует только критерии отбора, наличие продолжения и
доступные признаки. Временной порядок рядов архива не предполагается.
Время и уровень на Маврикии получены с изображений. Одна пара записана
за один день. Окна перекрываются, в каждом направлении одни срезы
могут использовать одинаковые события. Повторный анализ этих данных
не служит независимой проверкой поведения другого кашалота.

На 103 календарных датах по району и клану нашлись все 10 598
серий из №686. Нельзя считать, что сфотографированные киты произвели
записанные щелчки в тот же день. Погодная сводка за сутки по UTC
может не совпадать с местным временем. В typeexpiry второе число
относится к годам.
