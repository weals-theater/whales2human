"""Integrate the circular maximum gap over all relative shifts exactly."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise
from pathlib import Path
from statistics import mean
import runpy
import sys


def segments(left, right, shift):
    # Segment length and slope as the left track moves. Between two
    # coincidences all segment lengths are affine with slopes -1, 0, 1.
    points = sorted([((v+shift)%2,1) for v in left]+[(v,0) for v in right])
    points.append((2+points[0][0],points[0][1]))
    lines = {}
    for (a,k),(b,j) in pairwise(points):
        slope = j-k
        lines[slope] = max(lines.get(slope,0), b-a)
    return lines


def expected(left, right):
    knots = sorted({F(0),F(2)} | {(y-x)%2 for x in left for y in right})
    integral = F(0)
    for a,b in pairwise(knots):
        mid = (a+b)/2
        lines = segments(left,right,mid)
        cuts = {a,b}
        for i,j in combinations(lines,2):
            z = mid+(lines[j]-lines[i])/(i-j)
            if a<z<b:
                cuts.add(z)
        for low,high in pairwise(sorted(cuts)):
            d = (low+high)/2-mid
            integral += (high-low)*max(y+k*d for k,y in lines.items())
    return integral/2


def verify(pdf, script):
    if sha256(script.read_bytes()).hexdigest()!="1ac1a5b477c97d7b55a632552b7ba6fb1fd7c7594435d05fbf26f64582d459c5":
        raise ValueError("sparring_level.py")
    if sha256(pdf.read_bytes()).hexdigest()!="7488d49345b84da6364e8e38933ccd4db3ac206b452c4ff6d4b494ed068e38aa":
        raise ValueError("pinned PDF")
    source = runpy.run_path(str(script))
    values = []
    for panel,marks in sorted(source["read"](pdf,False).items()):
        _,_,(x0,t0),(x1,t1),_ = source["PLOTS"][panel]
        times = [[t0+(F(int(k))-F(x0))*(t1-t0)/(F(x1)-F(x0)) for k in xs] for xs,_ in marks.values()]
        results = []
        for anchor in range(t0,t1-1,2):
            left,right = [[x-anchor for x in track if anchor <= x < anchor+2] for track in times]
            if min(len(left),len(right))>=3:
                actual = max(segments(left,right,0).values())
                results.append((actual,expected(left,right)))
        values.append(tuple(map(mean,zip(*results))))
        print(panel,len(results),*map(float,values[-1]))
    a,b = map(mean,zip(*values))
    print("actual expected reduction",float(a),float(b),float(1-a/b))


verify(Path(sys.argv[1]),Path(sys.argv[2]))
