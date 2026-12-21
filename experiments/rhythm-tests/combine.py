"""Assemble the 50-row review sheet from the four result tables."""
import csv
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
SCOPES = {
 'movement':'S06 и S19A. По первым паузам серии A другой роли и предыдущей серии носителя P предсказываем частотный состав изменений ускорения носителя за шесть секунд после четвёртого щелчка A.',
 'spectrum':'S19A, S58B и S182C. По пяти спектрам носителя A в конце серии предсказываем положение первых двух пауз следующей серии местной роли 2 B относительно трёх пар соседних пауз A и первых двух пауз предыдущей серии P той же роли, что B.',
 'turngap':'S19A. Сравниваем доли длительности серий в четвертях по номерам пауз. X — изменение от P к A, Y — от P к B. Носителю принадлежат P и B, другой местной роли — A.',
 'continuation':'S01 и S02. На четвёртом щелчке при условии семи меток известны A,B,C с долями x. Сравниваем доли следующих трёх пауз с шестью порядками x. Ошибка d — сумма модулей разностей долей. I — прямой, R — обратный порядок, U — равные доли.'
}

def read(group,name):
    with (ROOT/group/name).open(encoding="utf-8",newline="") as f:
        return list(csv.reader(f,delimiter="\t"))


writer=csv.writer(sys.stdout,delimiter="\t",lineterminator="\n")
writer.writerow('Номер Набор Ключ Вопрос Выборка Предсказание Контроль Ближайшая_работа Результат Вердикт Ограничение'.replace('_',' ').split()[:7]+['Ближайшая работа','Результат','Вердикт','Ограничение'])
seen=set()
for group,scope in SCOPES.items():
    for idea,score in zip(read(group,'ideas.tsv'),read(group,'results.tsv'),strict=True):
        key,question,cue,target,control,near=idea
        name,result,status,limit=score
        assert name==key and key not in seen and status in {'открыта','отклонена','кандидат'}
        seen.add(key)
        writer.writerow([len(seen),group,key,question,scope,cue+' → '+target,control,near,result,status,limit])
assert len(seen)==50
