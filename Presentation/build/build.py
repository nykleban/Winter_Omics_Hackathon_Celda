"""Збирає Presentation/index.html з таблиць results/ і шаблону template.html.

Запуск з кореня репозиторію:  python Presentation/build/build.py
Потрібні лише pandas і numpy (вони вже є в requirements.txt).
"""
import itertools, json
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE.parent / "index.html"

R=str(ROOT/'results')+'/'
fs=pd.read_csv(R+'warmup_feature_selection.csv')
feat=[]
for ch in ['wv1','wv2','wv3','wv4','wv5']:
    for _,r in fs[fs.channel==ch].iterrows():
        st='kept' if r.status=='kept' else ('cv' if r.reason.startswith('b_') else 'corr')
        feat.append({'ch':ch,'st':st})
cond=pd.read_csv(R+'warmup_conditions.csv')
cond=cond[cond.compound!='DMSO'][['condition','compound','dose','pct_dmso','effect_strength','reproducibility']]
wells=pd.read_csv(R+'main_wells.csv')[['well','condition','compound','dose','cells']]
pca=pd.read_csv(R+'main_pca_scores_wells.csv')
wells=wells.merge(pca[['well','PC1','PC2']],on='well')
ev=pca['explained_variance_ratio'].tolist()[:2]
disc=pd.read_csv(R+'main_discrimination.csv')
def g(s,v,t):
    r=disc[(disc.scheme==s)&(disc.variant=='asinh(z), all features')&(disc.target==t)].iloc[0]
    return [float(r.accuracy),float(r.chance_perm_mean)]
d={'loro':g('LORO','','compound (4 classes)'),'lodo':g('LODO','','compound (4 classes)'),'loco':g('LOCO','','dose level (3 classes)')}
D={'feat':feat,'cond':cond.to_dict('records'),'wells':wells.to_dict('records'),'ev':ev,'disc':d}

# --- extra data for redesigned slides 3 and 4
R2=R
m=pd.read_csv(R2+'main_profile_similarity_pearson_z.csv',index_col=0)
order=[f'{c} {d}' for c in ['Piperine','Cmpd 1','Cmpd 2','Cmpd 3'] for d in ['EC20','EC50','EC90']]
mm=m.loc[order,order]
sc=[];sd=[];ot=[]
for a,b in itertools.combinations(order,2):
    ca,da=a.rsplit(' ',1);cb,db=b.rsplit(' ',1);v=float(mm.loc[a,b])
    (sc if ca==cb else sd if da==db else ot).append(v)
D['sim']={'order':order,'m':mm.values.tolist(),'means':{'comp':float(np.mean(sc)),'dose':float(np.mean(sd)),'other':float(np.mean(ot))}}


# --- шрифт Source Sans 3 (SIL OFL) вбудовується в сторінку, тож вона працює без інтернету
import base64
RANGES = {
    "cyrillic": "U+0301,U+0400-045F,U+0490-0491,U+04B0-04B1,U+2116",
    "latin": "U+0000-00FF,U+0131,U+0152-0153,U+02BB-02BC,U+02C6,U+02DA,U+02DC,U+2000-206F,U+20AC,U+2122,U+2191,U+2193,U+2212,U+2215",
}
fonts_css = ""
for name, rng in RANGES.items():
    b64 = base64.b64encode((HERE / "fonts" / f"source-sans-3-{name}-wght-normal.woff2").read_bytes()).decode()
    fonts_css += ("@font-face{font-family:'Source Sans 3';font-style:normal;font-weight:200 900;"
                  f"src:url(data:font/woff2;base64,{b64}) format('woff2');unicode-range:{rng}}}\n")

tpl = (HERE / "template.html").read_text(encoding="utf-8")
assert "/*DATA*/null" in tpl and "/*FONTS*/" in tpl
OUT.write_text(tpl.replace("/*FONTS*/", fonts_css).replace("/*DATA*/null", json.dumps(D, ensure_ascii=False)), encoding="utf-8")
print("OK:", OUT, f"({OUT.stat().st_size // 1024} KB)")
