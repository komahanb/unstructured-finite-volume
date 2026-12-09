import sys
# design_of.py log.txt : the thickness and chord of the last design iteration, comma separated
l = [x for x in open(sys.argv[1]) if x.startswith('design iteration ')][-1]
s = [float(x) for x in l.split('s =', 1)[1].split('mu =')[0].split()]
print(','.join(repr(x) for x in s[:8]), ','.join(repr(x) for x in s[8:16]))
