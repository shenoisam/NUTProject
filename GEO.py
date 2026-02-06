import requests
headers = {'Content-Type': 'application/json', "Accept": "application/json"}
f = open("osteogene.txt")
data1 = f.read()
f.close()
f2 = open("genenames.txt")
data2 = f2.read()
f2.close()

d1 = set(data1.split("\n"))
d2 = set(data2.split("\n"))
'''
d2_expanded = set()
d1_expanded = set()
for d in d2:
    response = requests.get(f"https://rest.genenames.org/search/alias_name/{d}",headers=headers)
    out = response.json()
    d2_expanded.add(d)
    if out["response"]["numFound"] >0:
        for ge in out["response"]['docs']:
            d2_expanded.add(ge["symbol"])

for d in d1:
    response = requests.get(f"https://rest.genenames.org/search/alias_name/{d}",headers=headers)
    out = response.json()
    d1_expanded.add(d)
    if out["response"]["numFound"] >0:
        for ge in out["response"]['docs']:
            d1_expanded.add(ge["symbol"])
'''



print(len(d2.intersection(d1)))
