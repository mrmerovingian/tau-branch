"""Cross-check both versions, data, navigation and page targets. Run with Python 3 and pypdf."""
from pathlib import Path
from datetime import datetime
import json
from pypdf import PdfReader

root=Path(__file__).resolve().parents[1]
def data(name):
    return json.loads((root/'data'/f'{name}.json').read_text())
keys=[row[0] for r,e,g in data('guide') for row in g]
essays=data('essays')
assert len(set(keys))==len(keys)==112 and set(keys)==set(essays)
assert all(len(v)==5 and all(v) for v in essays.values())
m=data('session')
assert (datetime.fromisoformat(m['cut_utc'])-datetime.fromisoformat(m['first_record_utc'])).total_seconds()==108159
assert m['goal']['active_seconds']==24*3600+56*60+51
usage=m['main_thread']
assert usage['input_tokens']+usage['output_tokens']==usage['total_tokens']
assert usage['cached_input_tokens']<=usage['input_tokens']
snap=data('metrics')
assert snap['goals'][0]['tokens_used']==m['goal']['tokens_used']
assert snap['goals'][0]['active_seconds']==m['goal']['active_seconds']
assert snap['first_record_utc']==m['first_record_utc']
assert len(snap['points'])==17 and snap['spawn_agent_calls']==3
points=snap['points']
for i,row in enumerate(points):
    assert row['total_tokens']==row['input_tokens']+row['output_tokens']
    assert row['cached_input_tokens']<=row['input_tokens']
    if i>0:
        assert row['utc']>points[i-1]['utc']
        for k in row.keys()-{'utc'}:assert row[k]>=points[i-1][k]
assert points[-1]['total_tokens']==1109157821 and points[-1]['followup_task_calls']==630
assert (datetime.fromisoformat(points[-1]['utc'])-datetime.fromisoformat(snap['first_record_utc'])).total_seconds()==115650
for lang,suffix in [('en','.html'),('ru','.ru.html')]:
    page=(root/('index'+suffix)).read_text()
    assert page.count('data-counts=')==17 and '32:07:30' in page and 'r2'+suffix in page
    assert 'b²I &lt; J &lt; 1' in (root/('r2'+suffix)).read_text()
    atlas=(root/('atlas'+suffix)).read_text()
    assert atlas.count('<details ')==len(keys)
    guide=PdfReader(root/'output'/'pdf'/f'branch-tau.{lang}.pdf')
    assert len(guide.pages)==120
    assert 'GPT-6.3 Astra' in guide.metadata.author
    assert sum(len(p.get('/Annots',[])) for p in guide.pages)>=112
    for i,k in enumerate(keys,1):
        page=guide.pages[i+5].extract_text()
        assert k+suffix in page and '\ufffd' not in page,(k,i)
        assert f'id="m-{k.split("/")[0]}"' in atlas
        assert f'branch-tau.{lang}.pdf#page={i+6}"' in atlas
        assert (root/(k+suffix)).is_file()
    print(lang, '112 essays, 120 pages, page numbers, source links and credits OK')
