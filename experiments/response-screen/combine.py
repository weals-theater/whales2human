"""Assemble the 50-row review sheet from the four result tables."""
import csv
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
SCOPES = {
    'tracks':'S06 и S19A. Вектор ускорения в следующие шесть секунд после четвёртой отметки A. Датчик носит другое животное по разметке.',
    'roles':'S19A. P и B у одного носителя. В конце промежуточной A от другой роли прогнозируем свойства уже отмеченной B.',
    'spectral':'S182C, S58B и S19A. Пять спектров носителя A и свойства следующей серии другой роли B при наличии её предыстории P.',
    'regions':'S01 и S02. На пятой отметке условно известна дальнейшая длина не менее восьми щелчков. Прогноз по трём скрытым интервалам.'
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
