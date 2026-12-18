import sys; sys.path.insert(0,'/opt/agentflopy/Agent-FloPy-bench/tasks/development_133/ref/MHT05')
from model import *
d='/opt/agentflopy/Agent-FloPy-bench/tasks/development_133/ref/MHT05/proto_'
print('ref',run(d+'ref'))
print('norate',run(d+'a',mwe_rate=False))
print('cell0',run(d+'ref',report='cell0'))
print('cell1',run(d+'ref',report='cell1'))
print('q_per_h',run(d+'b',q=45.))
