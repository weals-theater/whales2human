"""Assemble the 50-row review sheet from the four result tables."""
import csv
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
SCOPES = {
    'tracks':'S19A и S06, носитель датчика за шесть секунд после четвёртого щелчка другой роли. В контроле предыдущее движение.',
    'texture':'S19A, три серии P–A–B. Оценка межимпульсного интервала (IPI) четвёртого щелчка B. Вход до третьего щелчка B.',
    'islands':'Доминика, S58B и S19A. По пяти меткам носителя A оцениваем следующую серию другой роли B при наличии истории P.',
    'oceans':'S01 и S02. Известны четыре интервала до пятого щелчка. Оцениваем два будущих интервала при наличии семи щелчков.'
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
