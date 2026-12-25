"""Build a self-contained interval plot from the conditional fits."""
import pandas as pd
from pathlib import Path
root=Path(__file__).resolve().parent
def fetch(filename,case):
    a=pd.read_csv(root/(filename+'.csv'))
    a=a[a.case==case]
    if 'model' in a.columns:a=a[a.model=='slope']
    assert len(a)==1
    return a.iloc[0]
data=[
    ('Harvard plates alone','8 episodes','inclusive_comparisons','plates_only'),
    ('Harvard plates + Swift/BAT','10 episodes','inclusive_comparisons','base'),
    ('Multiple-night plates + BAT','8 episodes','comparisons','base'),
    ('Without V404 Cyg and GRO J1655−40','6 episodes','stress','drop_anchors')]
def percent(x):return 25*(x+1.5)
def fmt(x):return f'{x:+.3f}'.replace('-','−')
s="""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Rate exponent and orbital period</title><style>
*{box-sizing:border-box}
body{margin:0;font:14px/1.4 var(--font-sans,system-ui);color:var(--foreground,CanvasText)}
header{font-weight:650;font-size:17px;line-height:1.25}
p{margin:5px 0 12px;font-size:13px;color:var(--muted-foreground,GrayText)}
figure{margin:0}
.line{display:flex;gap:2px 10px;justify-content:space-between;align-items:baseline;flex-wrap:wrap}
.name{font-size:13px;font-weight:550}
.n{font-size:11px;color:var(--muted-foreground,GrayText);font-weight:400;margin-left:6px}
.num{font:12px/1.3 var(--font-mono,monospace);font-variant-numeric:tabular-nums}
.row{--ink:var(--chart-2,#357A88);margin-top:9px}
.row.focus{--ink:var(--chart-1,#2360B8)}
.focus .name,.focus .num{font-weight:720}
.track{position:relative;height:29px;margin:2px 12px 0}
.tick{position:absolute;border-left:1px solid var(--border,#bbb);top:2px;bottom:2px}
.tick.zero{border-color:var(--foreground,CanvasText);opacity:.75}
.tick.bench{border-left:1px dashed var(--muted-foreground,GrayText)}
.bar{position:absolute;top:13px;height:3px;border-radius:4px;background:var(--ink)}
.bar:before,.bar:after{content:'';position:absolute;top:-4px;left:0;width:2px;height:11px;background:var(--ink)}
.bar:after{right:0;left:auto}
.dot{position:absolute;top:9px;transform:translateX(-50%);width:11px;height:11px;background:var(--ink);border-radius:50%}
.focus .dot{height:13px;width:13px;top:8px}
.axis{position:relative;height:23px;margin:0 12px;border-top:1px solid var(--border,#bbb)}
.axis span{position:absolute;transform:translateX(-50%);font-size:11px;top:4px;font-variant-numeric:tabular-nums}
figcaption{font-size:12px;line-height:1.45;color:var(--muted-foreground,GrayText);margin:5px 0 0}
@media(max-width:560px){.line{display:block}.num{margin-top:2px}.n{display:none}.track{height:26px}.row{margin-top:7px}}
</style></head><body><header>Outburst rate versus orbital period</header>
<p>Fitted exponent β in rate ∝ P<sup>β</sup>, with exact 95% intervals. Positive values mean more frequent outbursts at longer periods.</p>
<figure aria-label="Conditional rate exponents and confidence intervals">"""
for idx,(lbl,n,file,case) in enumerate(data):
    a=fetch(file,case)
    s+=f'<div class="row {"focus" if idx==1 else ""}"><div class="line"><div class="name">{lbl}<span class="n">{n}</span></div><div class="num">{fmt(a.estimate)} &nbsp;[{fmt(a.lower)}, {fmt(a.upper)}]</div></div><div class="track" aria-hidden="true">'
    for x in [-1.5,-1,-.5,0,.5,1,1.5,2,2.5]:
        cls='zero' if x==0 else 'bench' if x==-.5 else ''
        s+=f'<i class="tick {cls}" style="left:{percent(x)}%"></i>'
    s+=f'<i class="bar" style="left:{percent(a.lower)}%;width:{25*(a.upper-a.lower)}%"></i><i class="dot" style="left:{percent(a.estimate)}%"></i></div></div>'
s+='<div class="axis">'
for x in [-1.5,-1,-.5,0,.5,1,1.5,2,2.5]:
    tick=f'{x:g}'.replace('-','−')
    s+=f'<span style="left:{percent(x)}%">{tick}</span>'
s+='''</div><figcaption>The solid line at 0 represents equal rates. The dashed line at −0.5 marks recurrence time proportional to √P. The last row removes the two longest-period systems from both surveys. Intervals hold detection efficiencies fixed.</figcaption></figure></body></html>'''
(root/'period.html').write_text(s)
