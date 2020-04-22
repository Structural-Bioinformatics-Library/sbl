import random

full_sources_path = '../demos/data/proteins-sources-ucancer-top-320-entries.in'
output_path = '../demos/data/balanced_random_sources.in'
n_sources = 55

sources = None
with open(full_sources_path) as full_sources:
    sources = [source for source in full_sources]

random.shuffle(sources)

with open(output_path, 'w') as out_file:
    for source in sources[:n_sources]:
        print(source)
        out_file.write(source)
