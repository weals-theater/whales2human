<a name="sources-and-researcher-credits"></a>

# Источники и авторы исследований

Здесь указано, откуда взяты данные для опубликованных в этом проекте работ. Мы благодарим исследователей, которые собрали или опубликовали исходные материалы. Прогнозы, правила отбора и сравнения относятся к нашему повторному анализу. За возможные ошибки отвечаем мы. Упоминание авторов исходных данных не означает, что они одобряют наши выводы.

**Каждый PR должен обновлять [журнал использования источников](#use-log)**. Это относится и к повторным проверкам, отрицательным результатам, исправлениям и изменениям в документации. В журнале экспериментов указывайте коды источников, а в отчёте давайте ссылки на соответствующие разделы этой страницы. Если цитируете результат за пределами проекта, укажите авторов исходных данных и их статью вместе с версией проекта, к которой относится результат.

<a name="use-log"></a>

## Журнал использования источников

| Дата | Ответственный и PR | Работа | Источники и их использование |
| --- | --- | --- | --- |
| 2026-12-20 | @DenisSergeevitch · запуск | [W01](discoveries/closing.md), [F03](theories/failed/one-click-left.md) | [S01](#s01-dominica-dialogues)–[S05](#s05-birth-encounter) · Интервалы между щелчками для прогноза окончания коды |
| 2026-12-20 | @DenisSergeevitch · запуск | [W02](discoveries/dive.md), [F02](theories/failed/descent-command.md) | [S01](#s01-dominica-dialogues), [S06](#s06-depth-and-posture) · Роли в разметке, время начала серий, глубина и угол наклона тела |
| 2026-12-20 | @DenisSergeevitch · запуск | [F04](theories/failed/dive-state.md) | [S01](#s01-dominica-dialogues), [S06](#s06-depth-and-posture) · Сохранённые результаты сопоставления типа коды с фазой погружения на исходной и отложенной выборках |
| 2026-12-20 | @DenisSergeevitch · запуск | [W03](discoveries/paired-starts.md) | [S01](#s01-dominica-dialogues), [S04](#s04-may-recordings) · Парные начала серий и повторное определение источников звука на майских записях |
| 2026-12-20 | @DenisSergeevitch · запуск | [W04](discoveries/fourth-click.md) | [S01](#s01-dominica-dialogues)–[S05](#s05-birth-encounter), [S07](#s07-wham-clips) · Начала и длины код, исправление разметки наложившихся серий |
| 2026-12-20 | @DenisSergeevitch · запуск | [F01](theories/failed/rapid-invitation.md) | [S08](#s08-hawaiian-array), [S09](#s09-whalesonic), [S10](#s10-crow-study) · Полевые аудиозаписи и идея для методики |
| 2026-12-20 | @DenisSergeevitch · запуск | [Текущие гипотезы](theories/current/) и [главная страница](README.md) | S01–S10 по ссылкам выше, [S11](#s11-cover) для иллюстрации |
| 2026-12-20 | @DenisSergeevitch · прямое обновление от руководителя проекта | [Инструкции для агента и обложка](LOG.md#contributions) | [S11](#s11-cover) · Восстановили иллюстрацию для экранов с высокой плотностью пикселей. [S12](#s12-autoresearch) · Адаптировали исследовательский цикл для агентов. Новых данных о китах нет. |

В новой строке укажите дату, ответственного, номер PR со ссылкой, код эксперимента, коды источников со ссылками и точное описание их использования. Явно отмечайте новые материалы, повторное использование и исправления в сведениях об авторах. Если исследовательские источники не понадобились, опишите изменение и добавьте фразу «Новых данных или внешних материалов нет». В предложении по будущей работе разграничьте уже использованные источники и те, которые только планируете использовать.

<a name="s01-dominica-dialogues"></a>

## S01 · Диалоги кашалотов у берегов Доминики

**Pratyusha Sharma, Shane Gero, Roger Payne, David F. Gruber, Daniela Rus, Antonio Torralba и Jacob Andreas** совместно с Project CETI и Dominica Sperm Whale Project. [Contextual and combinatorial structure in sperm whale vocalisations](https://doi.org/10.1038/s41467-024-47221-8) — о роли контекста и сочетаниях элементов в сигналах кашалотов. *Nature Communications* (2024). [Использованная версия репозитория](https://github.com/Project-CETI/sw-combinatoriality/tree/7228c8eed2cc27ddd23b74c51aeccec9d762389e).

- [sperm-whale-dialogues.csv](https://raw.githubusercontent.com/Project-CETI/sw-combinatoriality/7228c8eed2cc27ddd23b74c51aeccec9d762389e/data/sperm-whale-dialogues.csv) содержит временные отметки, сведения об установке регистратора и обозначения ролей, принятые в каждой записи. SHA-256 `1856c8bf915cc5ae6f928aaa2036cbbc6ad8840bb6e4f6a96aaeb96953215da2`.
- [DominicaCodas.csv](https://github.com/Project-CETI/sw-combinatoriality/blob/7228c8eed2cc27ddd23b74c51aeccec9d762389e/data/DominicaCodas.csv) — источник более ранних записей за 2005–2012 годы для W04. SHA-256 `53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45`.
- Статья распространяется по лицензии CC BY 4.0. В указанной версии репозитория с кодом отдельной лицензии мы не нашли. Здесь приведены ссылки на исходные файлы без самих файлов. Скрипты повторного анализа используют записи за семь дней, на которых разрабатывали метод. Их перечень приведён в [описании методики](experiments/README.md#which-recordings-count). В F04 сохранён результат первоначальной однократной проверки на записях за шесть более поздних дней.

<a name="s02-pacific-codas"></a>

## S02 · Коды кашалотов в Тихом океане

**Taylor A. Hersh, Shane Gero, Luke Rendell, Maurício Cantor, Lindy Weilgart и коллеги**, в том числе полевые и архивные группы, работавшие с тихоокеанскими записями. Их вклад отмечен в статье [Evidence from sperm whale clans of symbolic marking in non-human cultures](https://doi.org/10.1073/pnas.2201692119) о символических маркерах в культуре кланов кашалотов. *PNAS* (2022). См. [полный список авторов и участников](https://pmc.ncbi.nlm.nih.gov/articles/PMC9478646/).

[Проект на OSF](https://osf.io/ae6pd/) · [Тихоокеанская таблица, версия 2](https://osf.io/download/9hwmj/?version=2) · [Описание полей и исправление](https://osf.io/download/2jhd4/). Мы берём интервалы из всех подходящих строк файла `pacific_coda_data.csv`, включая длинные серии, которые не вошли в основную классификацию статьи. SHA-256 `96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf`. Исправление в архиве за ноябрь 2022 года касается длительности. Мы сами суммируем интервалы. В метаданных проекта не удалось найти отдельную лицензию на набор данных. Загружайте его с OSF.

<a name="s03-galapagos-codas"></a>

## S03 · Коды кашалотов у Галапагосских островов

**Gašper Beguš** разместил на OSF материалы [Spectral properties of sperm whale coda vowels off Galápagos Islands, Ecuador](https://osf.io/xbaur/) (2026) о спектральных свойствах «гласных» в кодах кашалотов. [Файл CSV](https://osf.io/download/tgn2u/) называется `codasp.galapagos.20260423.csv`. Мы используем только даты и интервалы, без учёта категорий «гласных». SHA-256 `7836c5e6c051927f2f4ead31414ad3250603664ceaadcb43edde3c5aa34c638d`. В метаданных проекта не удалось найти отдельную лицензию на набор данных. Загружайте его с OSF. Это отдельный архив. В S02 тоже есть записи с Галапагосских островов.

<a name="s04-may-recordings"></a>

## S04 · Майские записи

**Guy Gubnitsky, Yaly Mevorach, Shane Gero, David F. Gruber и Roee Diamant**. [Automatic detection and annotation of eastern Caribbean sperm whale codas](https://doi.org/10.1038/s41598-025-97009-z) — об автоматическом обнаружении и разметке код кашалотов в восточной части Карибского моря. *Scientific Reports* (2025). [Таблицы с разметкой](https://drive.google.com/drive/folders/18QCPA8cVxPD4j2qKmZoVAfSkJGHuSi5K) и [аудиозаписи](https://drive.google.com/drive/folders/1Q6jTnLI9OhtLmjRDMKodFG4sNUi2bCUE).

Записи сделаны 20 и 23 мая 2018 года. В [перечне исходных материалов](experiments/README.md#other-recordings) указан первый лист каждого отобранного файла. В W03 мы повторно проанализировали звук из `sw140b_Coda_27`. Мы различаем то, что слышно в записи, и то, как её первоначально разметили. Соблюдайте условия использования открытых папок, указанные авторами. В репозиторий не включены аудиозаписи и таблицы.

<a name="s05-birth-encounter"></a>

## S05 · Наблюдение за рождением кашалота

**Yaniv Aluma, Zethra Baron, Ricardo Barrett, Courtney Baumgartner, Gašper Beguš и коллеги**, Project CETI, Dominica Sperm Whale Project и группа разметки Хайфского университета. [Description of a collaborative sperm whale birth and shifts in coda vocal styles during key events](https://doi.org/10.1038/s41598-025-27438-3) — о помощи при родах и изменениях в звучании код в ключевые моменты. *Scientific Reports*. [Полный список участников и дополнительные материалы](https://pmc.ncbi.nlm.nih.gov/articles/PMC13022504/).

[CSV с разметкой Хайфского университета](https://drive.google.com/file/d/15y5Yt0IKtH9wzFNWkyzNdDUnhp-a62Kn/view) соответствует первому файлу таблиц в приложении к статье. Все 17 фрагментов относятся к одному наблюдению 8 июля 2023 года. SHA-256 `a5be2fc8c5f35efd3b5f815de7c9fcd4791e1e1e1e7eda8c116e399372f1e5b7`. В статье указана лицензия CC BY-NC-ND 4.0. Мы даём ссылки на исходные файлы и приводим сводные результаты расчётов.

<a name="s06-depth-and-posture"></a>

## S06 · Глубина и положение тела

**Ellen Jacobs, Shane Gero, Chloe Malinka, Pernille Tønnesen, Kristian Beedholm, Stacy DeRuiter и Peter Teglberg Madsen**. [The active space of sperm whale codas](https://doi.org/10.1242/jeb.246442) — о том, на каком расстоянии слышны коды кашалотов. *Journal of Experimental Biology* (2024). [Mendeley Data, версия 2](https://doi.org/10.17632/msvscjgtfp.2), 6 февраля 2024 года, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Мы сопоставили по времени данные S01 с измерениями давления и ориентации тела, которые датчики записывали с частотой 10 Гц. Сгладили ряд измерений глубины, оценили скорость погружения до сигнала и отметили последующие возвращения к поверхности. В [таблице погружений](experiments/dive-events.csv) приведена наша классификация событий. Исходные ряды показаний датчиков сюда не включены. Файлы и порядок их обработки указаны в [инструкции по воспроизведению расчётов](experiments/README.md#dive-forecasts).

<a name="s07-wham-clips"></a>

## S07 · Фрагменты аудио WhAM

**Orr Paradise, Pranav Muralikrishnan, Liangyuan Chen, Hugo Flores García, Bryan Pardo, Roee Diamant, David F. Gruber, Shane Gero и Shafi Goldwasser**. [WhAM](https://arxiv.org/abs/2512.02206), NeurIPS 2025. Звук записали участники [Dominica Sperm Whale Project](https://www.thespermwhaleproject.org/). [Набор данных DSWP](https://huggingface.co/datasets/orrp/DSWP), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). В W04 мы уточнили, к какому источнику относится более тихая серия, наложившаяся на другую в стереозаписи `1301.wav`. Аудио здесь не распространяется.

<a name="s08-hawaiian-array"></a>

## S08 · Система гидрофонов у Гавайских островов

**NOAA Pacific Islands Fisheries Science Center**. [Hawaiian Islands Cetacean and Ecosystem Assessment Survey 2017, towed array data](https://doi.org/10.25921/e12p-gj65) — данные с буксируемой системы гидрофонов, полученные в 2017 году при обследовании китообразных и экосистем у Гавайских островов. Их обработали и разметили для семинара DCLDE 2022 года на острове Оаху. [Данные, правила цитирования и сведения об обнаруженных сигналах](https://www.soest.hawaii.edu/ore/dclde/dataset/). В F01 использованы шестиканальные записи полевых наблюдений 121, 196, 264 и 266. [Время выбранных фрагментов](theories/failed/rapid-invitation.md#hawaii). Соблюдайте рекомендации архива по указанию авторства и повторному использованию. Мы публикуем только результаты подсчётов.

<a name="s09-whalesonic"></a>

## S09 · WhaleSonic

**Jörg Rychen, Arvid Berg, Jerome Cohen, Isabel Driscoll, Alexander Eckerle, Valeria Falletta, Olga Filatova, Lena Gies, Pascale Hatt, Adrian Hiss, Franziska Krimmer, Corinna Lorenz, Joseph Mine, Charlotte Mommsen, Florian Schmidt, Rik Ubaghs, Kaja Wierucka и Richard Hahnloser**. [WhaleSonic, hydrophone array recordings of cetaceans in northern Norway, 2023–2024](https://doi.org/10.3929/ethz-b-000722140) — записи китообразных, сделанные системой гидрофонов на севере Норвегии в 2023–2024 годах. ETH Zurich (2026), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). В F01 мы сравниваем относительное время прихода звука по фрагменту от 2 января 2024 года, 18:18:30 UTC. Разницы во времени рассчитаны нами, интерпретация также наша.

<a name="s10-crow-study"></a>

## S10 · Исследование ворон

**Maddie Cusimano, Benjamin Hoffman, Carlos Guzón-García и коллеги**. [Repertoire-behavior mapping reveals signal functions in cooperatively breeding crows](https://sciety.org/articles/activity/10.64898/2026.04.02.715916) — о функциях сигналов у ворон, совместно выращивающих потомство. [Препринт](https://doi.org/10.64898/2026.04.02.715916) (2026). Для F01 мы позаимствовали идею сопоставить звуковой сигнал с действием, зарегистрированным независимо от него. Способ проверки ритма для кашалотов разработали сами. Данные о воронах, иллюстрации и программный код из этой работы мы не использовали.

<a name="s11-cover"></a>

## S11 · Обложка

Руководитель проекта предоставил исходную иллюстрацию размером 2688 × 1376 пикселей. Мы использовали генератор изображений OpenAI, чтобы сделать надписи и экран прибора более чёткими. [Обновлённая обложка](assets/sperm-whale-coda-2x.webp) сохранена без потерь в формате WebP размером 1752 × 897 пикселей и отображается с шириной до 876 пикселей. Графики и подписи служат иллюстрацией и в анализе не участвуют.

<a name="s12-autoresearch"></a>

## S12 · Autoresearch

Udit Goenka, [Autoresearch v2.2.2](https://github.com/uditgoenka/autoresearch/tree/050e30dc4ba0974b03f2873111b9901ec3211390/.agents/skills/autoresearch) (2026), [лицензия MIT и уведомление об авторских правах](.agents/skills/autoresearch/LICENSE). В [инструкции агента, включённой в проект](.agents/skills/autoresearch/SKILL.md), мы адаптировали [исследовательский цикл Classic](https://github.com/uditgoenka/autoresearch/blob/050e30dc4ba0974b03f2873111b9901ec3211390/.agents/skills/autoresearch/autoresearch.md) для изучения общения кашалотов. Агент определяет план исследования по материалам репозитория, фиксирует несбывшиеся прогнозы, проверяет выводы на независимых наблюдениях и готовит один набор изменений. Указание авторства относится к методике. Из исходной разработки в проект включён только порядок проведения исследования.

<a name="adding-credit"></a>

## Как указать авторство

Сохраняйте коды источников. Укажите исследователей или хранителей данных, название, год, постоянную ссылку, идентификаторы записей или таблиц, версию или контрольную сумму, лицензию или невыясненные условия использования. Опишите, что вы изменили или измерили. Если сократили список авторов, дайте ссылку на полный. При необходимости отдельно укажите, кто собирал данные в полевых условиях, кто выполнил разметку, кто написал код и кто затем повторно использовал материалы. Если сведения об авторстве изменились, зафиксируйте исправление в новом PR. [Лицензия MIT этого проекта](LICENSE) распространяется на собственные работы проекта и не даёт дополнительных прав на чужие материалы.
