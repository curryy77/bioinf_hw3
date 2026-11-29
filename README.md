# Домашнее задание 3. RNA-seq

Сравнил 3 контрольных образца мышиных фибробластов и 3 образца на седьмой день после индукции OSKM. Обработал все **122 244 061 чтение**.

## Ноутбуки

1. [Чтения и ALL.counts](src/hw3_alignment.ipynb) — Python.
2. [DESeq2](src/hw3_deseq2.ipynb) — R.
3. [GO](src/hw3_go.ipynb) — R.

Весь код находится в этих трёх ноутбуках.

Примеры преподавателя: [выравнивание](https://colab.research.google.com/drive/120VEu4Rzv0qVRMsNH-Fy86hG0YjvORpJ), [DESeq2](https://colab.research.google.com/drive/1xm0IfYTcITRjSvZgjzTsv0UquC1lcjhC).

Данные: [ENA PRJNA319261](https://www.ebi.ac.uk/ena/browser/view/PRJNA319261), [GEO GSE80550](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE80550). Номера образцов, ссылки на FASTQ и MD5 — в [samples.tsv](data/samples.tsv). Чтения одиночные, по 65 п.н. В обеих группах scrambled shRNA; сравниваю именно эффект индукции OSKM.

## Что делал

1. Скачал FASTQ, сверил MD5 и запустил FastQC 0.12.1.
2. Выровнял чтения HISAT2 2.2.3 на mm10: `-p 3`, одиночные чтения, без обрезки.
3. Оставил первичные выравнивания с `NH = 1`.
4. Посчитал чтения HTSeq 2.0.9 по GENCODE M25: `union`, `stranded=no`, `MAPQ ≥ 10`.
5. Запустил DESeq2 1.50.2: `~ condition`, OSKM против контроля, `padj < 0.01`. Гены по низким счётчикам заранее не отбирал.
6. Проверил GO гипергеометрическим тестом с поправкой BH.

Образцы обрабатывал по одному. 

## FastQC

Качество оснований и адаптеры — PASS у всех шести образцов. Минимальное среднее качество — Q33, максимум адаптеров — 0.22%.

| Образец | Длина, п.н. | GC, % | Минимум среднего Q по позиции | Оценка дупликации, % | Максимум адаптеров, % |
| --- | --- | --- | --- | --- | --- |
| c1 | 65 | 49.00 | 33.00 | 56.00 | 0.21 |
| c2 | 65 | 49.00 | 33.04 | 55.43 | 0.21 |
| c3 | 65 | 47.00 | 33.08 | 61.22 | 0.21 |
| r1 | 65 | 49.00 | 33.02 | 53.71 | 0.20 |
| r2 | 65 | 47.00 | 33.04 | 53.68 | 0.21 |
| r3 | 65 | 49.00 | 33.05 | 55.59 | 0.22 |

![Статусы FastQC](reports/figures/FastQC_status.png)

![Качество чтений](reports/figures/FastQC_per_base_quality.png)

![Дупликация](reports/figures/FastQC_duplication.png)

У всех образцов есть FAIL по составу оснований и дупликации. Для RNA-seq это может быть связано с [подготовкой библиотеки](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/3%20Analysis%20Modules/4%20Per%20Base%20Sequence%20Content.html) и высокой экспрессией отдельных генов. Поэтому одинаковые чтения не удалял: этот тест [не отделяет технические дубликаты от биологических](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/3%20Analysis%20Modules/8%20Duplicate%20Sequences.html). В [FastQC 0.12.x](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) дупликация оценивается по первым 50 основаниям.

Отчёты HTML: [c1](reports/fastqc/SRR3414635_fastqc.html), [c2](reports/fastqc/SRR3414636_fastqc.html), [c3](reports/fastqc/SRR3414637_fastqc.html), [r1](reports/fastqc/SRR3414629_fastqc.html), [r2](reports/fastqc/SRR3414630_fastqc.html), [r3](reports/fastqc/SRR3414631_fastqc.html). Их можно скачать и открыть в браузере. [Сводка FastQC](reports/fastqc_statistics.tsv).

## Выравнивание

| Образец | SRR | Тип | Исходные чтения | Выровнено | % | Уникально | % уникальных | Назначено генам |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| c1 | SRR3414635 | контроль | 20 956 475 | 20 714 487 | 98.85 | 18 636 925 | 88.93 | 16 462 846 |
| c2 | SRR3414636 | контроль | 20 307 147 | 20 073 584 | 98.85 | 18 032 609 | 88.80 | 15 942 590 |
| c3 | SRR3414637 | контроль | 20 385 570 | 20 148 694 | 98.84 | 18 043 299 | 88.51 | 15 914 244 |
| r1 | SRR3414629 | индукция OSKM | 21 106 089 | 20 864 963 | 98.86 | 18 573 297 | 88.00 | 16 224 226 |
| r2 | SRR3414630 | индукция OSKM | 15 244 711 | 15 076 437 | 98.90 | 13 320 568 | 87.38 | 11 583 752 |
| r3 | SRR3414631 | индукция OSKM | 24 244 069 | 23 964 377 | 98.85 | 21 159 363 | 87.28 | 18 613 382 |

Проценты считаю от всех исходных чтений. «Выровнено» включает уникальные и множественные выравнивания. На гены попадают только однозначно назначенные чтения. Остальные категории HTSeq сохранены в [data/counts](data/counts).

## DESeq2

В матрице **55 401 ген**, из них 31 104 с ненулевыми счётчиками. Значимых — **6 747**: 3 848 повышены, 2 899 понижены после OSKM.

`padj` рассчитан для 20 115 генов. В полном результате оставлены все гены, включая строки с `NA`.

![MA-plot](reports/figures/MA_plot.png)

Положительный log2FC означает повышение после OSKM. Значимые гены выделены цветом; shrinkage не применял.

![Расстояния между образцами](reports/figures/sample_distance_heatmap.png)

Контроль и OSKM разделились на два кластера. Среднее расстояние внутри групп — 22.07, между группами — 82.92. Использовал rlog с `blind=TRUE` и евклидово расстояние.

![PCA](reports/figures/PCA.png)

PCA построена по 500 наиболее изменчивым генам. PC1 объясняет 99.4% вариации, PC2 — 0.2%.

Десять генов с наименьшим `padj`:

| gene_name | geneID | baseMean | log2FoldChange | pvalue | padj |
| --- | --- | --- | --- | --- | --- |
| Cdh1 | ENSMUSG00000000303.12 | 2836.76 | 5.84 | 0 (численный предел) | 0 (численный предел) |
| Podxl | ENSMUSG00000025608.9 | 4423.32 | 8.30 | 0 (численный предел) | 0 (численный предел) |
| Dsp | ENSMUSG00000054889.10 | 6930.86 | 4.65 | 0 (численный предел) | 0 (численный предел) |
| Miat | ENSMUSG00000097767.8 | 4122.62 | 6.58 | 0 (численный предел) | 0 (численный предел) |
| Krt14 | ENSMUSG00000045545.8 | 4116.10 | 9.13 | 3.38e-320 | 1.36e-316 |
| Nccrp1 | ENSMUSG00000047586.4 | 2415.98 | 7.43 | 1.16e-311 | 3.89e-308 |
| Klk10 | ENSMUSG00000030693.10 | 1286.65 | 5.44 | 1.92e-304 | 5.50e-301 |
| Itgb4 | ENSMUSG00000020758.15 | 6449.90 | 4.27 | 4.82e-303 | 1.21e-299 |
| Krt16 | ENSMUSG00000053797.10 | 2378.87 | 7.99 | 1.79e-297 | 4.00e-294 |
| Tgm2 | ENSMUSG00000037820.15 | 3956.64 | 4.03 | 4.78e-294 | 9.62e-291 |

У четырёх генов p-value и `padj` округлились до численного нуля из-за очень малых значений. Это не буквально нулевая вероятность.

![Нормализованные счётчики](reports/figures/normalized_counts_top6.png)

Для топ-6 показаны все повторы. Счётчики нормализованы DESeq2; шкала — `log10(count + 1)`.

![Топ-40 генов](reports/figures/top_genes_heatmap.png)

Здесь rlog-значения стандартизованы по строкам: цвет сравнивает образцы внутри одного гена.

## GO

Использовал `org.Mm.eg.db` и `GO.db` 3.22.0. Фон — гены с рассчитанным `padj` и GO-аннотацией, как рекомендует [GO](https://geneontology.org/docs/go-enrichment-analysis/).

| set | input_genes | genes_with_GO | coverage_percent |
| --- | --- | --- | --- |
| DESeq2_background | 20115 | 15359 | 76.36 |
| DESeq2_significant | 6747 | 6378 | 94.53 |

Брал `GOALL` с предками термов и всеми типами доказательств. Минимум — 5 генов фона на терм. Поправка BH общая для BP, MF и CC, включая термы без пересечений. Получилось **1 237 значимых термов** при FDR < 0.05.

| GO_ID | ontology | term | overlap | fold_enrichment | p_value | FDR |
| --- | --- | --- | --- | --- | --- | --- |
| GO:0050896 | BP | response to stimulus | 3281 | 1.12 | 4.28e-32 | 4.38e-28 |
| GO:0032501 | BP | multicellular organismal process | 2814 | 1.14 | 7.40e-32 | 4.38e-28 |
| GO:0048856 | BP | anatomical structure development | 2523 | 1.14 | 1.32e-26 | 3.91e-23 |
| GO:0009888 | BP | tissue development | 1019 | 1.26 | 1.01e-25 | 1.99e-22 |
| GO:0005515 | MF | protein binding | 3666 | 1.10 | 4.50e-26 | 1.07e-22 |
| GO:0005488 | MF | binding | 4916 | 1.04 | 3.08e-15 | 6.75e-13 |
| GO:0097367 | MF | carbohydrate derivative binding | 955 | 1.15 | 4.98e-10 | 5.37e-08 |
| GO:0042802 | MF | identical protein binding | 998 | 1.14 | 3.19e-09 | 2.82e-07 |
| GO:0071944 | CC | cell periphery | 2166 | 1.17 | 9.31e-29 | 3.68e-25 |
| GO:0005886 | CC | plasma membrane | 1951 | 1.16 | 1.03e-22 | 7.15e-20 |
| GO:0005576 | CC | extracellular region | 807 | 1.26 | 8.01e-20 | 4.13e-17 |
| GO:0110165 | CC | cellular anatomical structure | 6088 | 1.02 | 1.50e-18 | 5.93e-16 |

![GO](reports/figures/GO_enrichment.png)

![GO для повышенных и пониженных генов](reports/figures/GO_directions.png)

Для повышенных и пониженных генов сделал отдельные анализы с тем же фоном и отдельной поправкой BH. Версии баз: [org.Mm.eg.db](reports/org_Mm_eg_db_metadata.tsv), [GO.db](reports/GO_db_metadata.tsv).

## Что получилось

Контроль и OSKM заметно различаются. У **6 747 генов** изменилась экспрессия. В повышенном списке выделяются репликация ДНК (FDR = 3.59e-18) и клеточный цикл (1.20e-11). В пониженном — сигналы от поверхностных рецепторов (7.29e-25) и миграция клеток (1.75e-21).

Это изменения на седьмой день после OSKM. По ним нельзя сказать, что все клетки уже стали иПСК. GO показывает состав списка генов, а не скорость деления или миграции.

## Файлы

| Файл | Содержимое |
| --- | --- |
| [ALL.counts](data/ALL.counts) | Исходные целые счётчики: гены × 6 образцов |
| [ALL.info](data/ALL.info) | Группы и номера SRR, в порядке столбцов матрицы |
| [differentially_expressed_genes.txt](data/differentially_expressed_genes.txt) | Результат DESeq2 для всех генов, как требуется в PDF |
| [significant_genes_FDR001.tsv](data/significant_genes_FDR001.tsv) | Только значимые гены |
| [normalized_counts.tsv](data/normalized_counts.tsv) | Нормализованные счётчики DESeq2 |
| [GO_all_results.tsv](data/GO_all_results.tsv) | Все проверенные GO-термы, p-value и FDR |
| [GO_significant_with_genes.tsv](data/GO_significant_with_genes.tsv) | Значимые термы и связанные DE-гены |
| [run_manifest.json](reports/run_manifest.json) | Версии, параметры, источники и контрольные суммы |

В `src` — три ноутбука, в `data` — таблицы, в `reports` — графики и отчёты. Большие исходные и промежуточные файлы в папку для сдачи не включены.

Для повторного запуска: Python 3.12, пакеты из `requirements.txt`, R 4.5 с ядром IRkernel; ноутбуки 1 → 2 → 3, ячейки сверху вниз. `RECOUNT = False` использует готовые счётчики. Полный пересчёт с `True` требует Java, FastQC, HISAT2 и `curl`; пути задаются в первом ноутбуке.
