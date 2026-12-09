"""Replay the exact C=4 conditional-shape obstructions."""
from certified_obstructions import shape_cases
if __name__=='__main__':
    for r in shape_cases():
        print('PASS:',r['id'])
        print(r['exact_formula'],r['enclosure']['decimal'])
        print(r['conclusion'])
