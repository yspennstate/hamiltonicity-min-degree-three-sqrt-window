import json,sys
d=json.load(open('cubic_reps.json'))[sys.argv[1]]
for g in d:
    print(sys.argv[1],g['aut'],len(g['edges']),' '.join(f'{a} {b}' for a,b in g['edges']))
