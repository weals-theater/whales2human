# Движение носителя метки и последовательные кормовые серии

Нужны Python с NumPy и SciPy, проверено на 3.14.6, 2.5.5 и 1.18.1. Точные пороги и условия отказа даны в [протоколе](protocol.md) и [таблице вопросов](ideas.tsv). Задайте внешний каталог D. Из этой папки выполните команды ниже.

```sh
python3 -IB screen.py "$D"
python3 -IB validate.py "$D"
```

- Для движения скачайте метки Jacobs и соавторов S06 и роли Assayag и соавторов S19A. [Инструкция загрузки №670](https://github.com/weals-theater/whales2human/blob/bd830f905c4c282932ea811c5a4abfd648bc41c7/experiments/README.md#order-of-two-angular-paths) создаёт S19A/retag.csv и двенадцать файлов S06. Скопируйте также [реестр контрольных сумм](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/experiments/translator/sensors.sha256) в experiments/translator/sensors.sha256 внутри D.
- Для кормовых серий следуйте [инструкции №744](https://github.com/weals-theater/whales2human/blob/f7f3fa6690376b043b9e5a75760b8270ba009753/experiments/README.md#click-count-dispersion). Нужны data/manifest.csv, data/dswp/buzz_events.csv, data/dswp/buzz_clicks.csv и sw17_196a_data.mat. [Авторы и условия](https://github.com/weals-theater/whales2human/blob/f7f3fa6690376b043b9e5a75760b8270ba009753/SOURCES.md#s744a-azores-click-trains) и [данные Tønnesen](https://doi.org/10.5061/dryad.tqjq2bvwg). Исходные файлы в публикацию не входят.

Первая команда выдаёт [12 оценок](results.tsv). Контроль со сдвигом использует будущие признаки и служит только проверкой. При одновременной записи нескольких китов роль неносителя не устанавливает личность источника и факт восприятия звука. [№777](https://github.com/DenisSergeevitch/whales2human/pull/777) отклонил односторонний прогноз при учёте обратных переходов.

Вторая команда независимо воспроизводит longest-run и дополнительно проверяет чувствительность к прореживанию, номеру щелчка и границе 10%. Средняя абсолютная ошибка на одной азорской метке стала меньше на 0,73%. В 46 непересекающихся парах выигрыш остался, но девятый и одиннадцатый щелчки дают сходные результаты. Оснований выделять именно десятый щелчок нет.

При повторной сверке появился близкий [№784](https://github.com/DenisSergeevitch/whales2human/pull/784). Там используются парные приборы и регулярные щелчки в десятисекундных окнах. Здесь descent-surprise проверяет расхождение темпов двух ролей в коротких кодах на одной метке и непрерывную шестисекундную ошибку экстраполяции. У данного расчёта нет преимущества над сдвигом признака. Отдельная заявка по этой теме не подавалась.
