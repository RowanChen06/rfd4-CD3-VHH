import glob, os, re, collections

ROOT = r'D:\OO\H200\CD3-VHH'


def kv(path, sep='\t'):
    d = {}
    for i, line in enumerate(open(path, encoding='utf-8', errors='replace')):
        parts = line.rstrip('\n').split(sep)
        if i == 0:
            hdr = parts
            continue
        if len(parts) == len(hdr):
            d[parts[0]] = dict(zip(hdr, parts))
    return d


print('==== stage6 generation status (36) ====')
gen = []
for p in glob.glob(os.path.join(ROOT, '6_refine_eval', '_logs', 'run_status', '*.tsv')):
    d = kv(p)
    for k, v in d.items():
        gen.append((os.path.basename(p), v.get('started'), v.get('finished'),
                    int(v.get('elapsed_seconds', -1) or -1), v.get('exit_code'), v.get('children')))
print('tasks', len(gen), 'sum_s', sum(x[3] for x in gen))
print('start', min(x[1] for x in gen), 'end', max(x[2] for x in gen))
el = sorted(x[3] for x in gen)
print('elapsed min/median/max', el[0], el[len(el) // 2], el[-1])
print(gen[0])

print('\n==== stage2 cif entry times ====')
times = []
for p in glob.glob(os.path.join(ROOT, '2_annotated-cif', 'inputs', '*', '*', '*.cif')):
    txt = open(p, encoding='utf-8', errors='replace').read(4000)
    m = re.search(r'_entry\.date\s+(\S+)', txt)
    t = re.search(r'_entry\.time\s+(\S+)', txt)
    if m and t:
        times.append((m.group(1) + 'T' + t.group(1), os.path.basename(p)))
for x in sorted(times):
    print(x)

print('\n==== stage5 driver log timestamps ====')
for name in ('driver_20261130_013338.log', 'driver_20261130_013420.log', 'driver_20261130_013823.log'):
    p = os.path.join(ROOT, '5_evaluation_aggregation', '_logs', name)
    lines = [l for l in open(p, encoding='utf-8', errors='replace')]
    print(name, 'first:', lines[0][:80] if lines else '', '| last:', lines[-1][:120] if lines else '')

for name in ('agg_driver.out', 'clu_driver.out', 'report_driver.out', 'eval_driver.out', 'frameworks_driver.out'):
    p = os.path.join(ROOT, '5_evaluation_aggregation', '_logs', name)
    lines = [l for l in open(p, encoding='utf-8', errors='replace')]
    print(name, len(lines), 'lines | first:', lines[0][:90] if lines else '', '| last:', lines[-1][:90] if lines else '')

print('\n==== stage6 logs ====')
for name in ('generate_driver.log', 'eval_driver.log', 'aggregate.log', 'compare.log'):
    p = os.path.join(ROOT, '6_refine_eval', '_logs', name)
    lines = [l for l in open(p, encoding='utf-8', errors='replace')]
    print(name, len(lines), 'lines | first:', lines[0][:90] if lines else '', '| last:', lines[-1][:90] if lines else '')
