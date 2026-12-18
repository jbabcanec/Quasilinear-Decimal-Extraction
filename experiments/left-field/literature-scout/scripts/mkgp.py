import re, sys
# reuse relations.py output by re-running its logic, then emit Z list
exec(open('relations.py').read().split("# write gp script")[0])
with open('rel2.gp','w') as fh:
    fh.write('default(parisize, 800000000);\n')
    fh.write('M = %s;\n' % ('[' + ';'.join(','.join(str(r[4].get(p, 0)) for p in P) for r in C) + ']'))
    fh.write('al = %s;\n' % ('[' + ','.join('%.6f' % r[0] for r in C) + ']'))
    fh.write('Z = %s;\n' % ('[' + ','.join('(%d)+(%d)*I' % (10**r[1]-r[2], -r[3]) for r in C) + ']'))
    fh.write(open('rel2_tail.gp').read())
