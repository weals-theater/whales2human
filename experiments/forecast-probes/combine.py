"""Assemble the 50-row review sheet from the four result tables."""
import csv
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
SCOPES = {
 'sensors':'S06 и S19A. Направление магнитного поля на датчике носителя за шесть секунд после четвёртого щелчка другой роли A. P — предыдущая серия носителя.',
 'timbre':'S19A, S58B и S182C. По пяти спектрам носителя A прогнозируем распределение времени в следующей серии B другой роли с учётом более ранней P.',
 'passages':'S19A. P и B принадлежат носителю по разметке. После серии другой роли A прогнозируем положение B на временной сетке P.',
 'latitude':'S01 и S02. На четвёртом щелчке известны интервалы A,B,C. Предсказываем победу первого правила над вторым по сумме абсолютных ошибок времени пятого и шестого щелчков.'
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
