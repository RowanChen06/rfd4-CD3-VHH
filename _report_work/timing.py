import glob, os, re, sqlite3, collections, json

ROOT = r'D:\OO\H200\CD3-VHH'


def kv(path):
    d = {}
    try:
        for line in open(path, encoding='utf-8', errors='replace'):
            parts = line.rstrip('\n').split('\t')
            if len(parts) >= 2:
                d[parts[0]] = parts[1]
    except Exception as e:
        d['_err'] = str(e)
    return d


print('==== ledger runs ====')
con = sqlite3.connect(os.path.join(ROOT, '0_campaign_ledger', 'campaign.sqlite'))
con.row_factory = sqlite3.Row
rows = con.execute('select id, status, started_at, finished_at, gpu_hours, cluster from runs order by started_at').fetchall()
for r in rows:
    print(f"{r['id']:34s} {r['started_at']} -> {r['finished_at']}  gpu_h={r['gpu_hours']}")
con.close()

print('\n==== stage3 rerun (70) ====')
s3 = []
for p in glob.glob(os.path.join(ROOT, '3_small_generate_eval', 'P12', '*', 'seed_*', 'run_status.tsv')) + \
         glob.glob(os.path.join(ROOT, '3_small_generate_eval', 'P123', '*', 'seed_*', 'run_status.tsv')):
    d = kv(p)
    s3.append((p, d.get('started'), d.get('finished'), int(d.get('elapsed_seconds', -1) or -1), d.get('exit_code')))
print('tasks', len(s3), 'sum_elapsed_s', sum(x[3] for x in s3 if x[3] > 0))
print('start range', min(x[1] for x in s3), max(x[1] for x in s3))
print('finish range', min(x[2] for x in s3), max(x[2] for x in s3))

print('\n==== stage4 batches ====')
s4 = []
for p in glob.glob(os.path.join(ROOT, '4_expend_generate', 'scale', '*', '*', 'batch*', 'run_status.tsv')):
    d = kv(p)
    s4.append((os.path.basename(os.path.dirname(p)), d.get('started'), d.get('finished'),
               int(d.get('elapsed_seconds', -1) or -1), d.get('generated_cifs')))
for x in sorted(s4):
    print(x)
print('sum', sum(x[3] for x in s4))

print('\n==== stage5 shards ====')
for p in sorted(glob.glob(os.path.join(ROOT, '5_evaluation_aggregation', '_logs', 'run_status_job*.tsv'))):
    d = kv(p)
    print(os.path.basename(p), {k: d.get(k) for k in ('started', 'finished', 'elapsed_seconds', 'exit_code', 'designs') if k in d})

print('\n==== stage5 other logs ====')
for p in sorted(glob.glob(os.path.join(ROOT, '5_evaluation_aggregation', '_logs', '*'))):
    if os.path.isfile(p):
        print(os.path.basename(p), os.path.getsize(p))

print('\n==== stage6 logs tree ====')
for p in sorted(glob.glob(os.path.join(ROOT, '6_refine_eval', '_logs', '*')))[:20]:
    print(p, os.path.getsize(p) if os.path.isfile(p) else '<dir>')
