
import json

f = open("data.json")
data = f.read()
f.close() 

j_data = json.loads(data)


interactions = set()
for d in j_data['data']: 
  if d['object'] == 'interactor':
     interactions.add(d['label'])

for y in list(interactions):
  print(y)
