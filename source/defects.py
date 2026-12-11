# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Relate primary face crossings to exact constituent order."""
from bisect import bisect_right
from collections import Counter
from itertools import accumulate
import json
import author as a

def cohorts():
    d=a.RUN/'whole/raw'
    source=d/'export/constituents'
    order=json.loads((d/'constituent-order.json').read_bytes())['order']
    counts=[len(a.native.decode_geometry(source/(name+'.10d'))[1]) for name in order]
    ends=list(accumulate(counts))
    values=json.loads((d/'crossings.json').read_bytes())['properNonAdjacentCrossings']
    for names,count in Counter(tuple(sorted(order[bisect_right(ends,i)] for i in pair)) for pair in values).most_common():
        print(count,*names)

if __name__=='__main__':
    cohorts()
