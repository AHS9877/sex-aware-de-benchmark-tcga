#!/usr/bin/env python3
"""Sex-aware differential-expression benchmark across six TCGA cancers (UCSC Xena HiSeqV2).
Strategies for tumour-vs-normal DE: ignore sex, adjust for sex, sex-stratified (inverse-variance
meta-analysis of female/male effects), and tumour-by-sex interaction (average effect).
Also produces a female-vs-male tumour DE catalogue as a reusable resource."""
import numpy as np, pandas as pd
from scipy import stats
from pathlib import Path
BASE=Path(__file__).parent; DATA=BASE/'data'; RES=BASE/'results'; RES.mkdir(exist_ok=True)
CANCERS=['LUAD','LUSC','COAD','STAD','KIRC','HNSC']
SEX_GENES=['XIST','RPS4Y1','DDX3Y','KDM5D','UTY','USP9Y','ZFY','EIF1AY','NLGN4Y','TMSB4Y','PRKY','TXLNGY']

def bh(p):
    p=np.asarray(p,dtype=float); out=np.full(len(p),np.nan); ok=np.isfinite(p)
    pv=p[ok]; n=len(pv); o=np.argsort(pv); ranked=pv[o]*n/(np.arange(n)+1)
    q=np.minimum.accumulate(ranked[::-1])[::-1]; tmp=np.empty(n); tmp[o]=np.minimum(q,1); out[ok]=tmp; return out

def ols(Y,X):
    """Y genes x samples, X samples x k. Returns coef, se, p for each column."""
    XtX_inv=np.linalg.pinv(X.T@X); beta=Y@X@XtX_inv.T if False else (XtX_inv@X.T@Y.T).T
    resid=Y-(X@beta.T).T; dof=len(X)-np.linalg.matrix_rank(X)
    s2=(resid**2).sum(1)/dof; se=np.sqrt(np.outer(s2,np.diag(XtX_inv)))
    t=beta/se; p=2*stats.t.sf(np.abs(t),dof); return beta,se,p

def de_table(genes,coef,se,p):
    return pd.DataFrame({'gene':genes,'log2FC':coef,'se':se,'p':p,'fdr':bh(p)})

summary=[]; catalog=[]; overlaps=[]
for c in CANCERS:
    expr=pd.read_csv(DATA/f'{c}_HiSeqV2.gz',sep='\t',index_col=0)
    clin=pd.read_csv(DATA/f'{c}_clinicalMatrix',sep='\t',low_memory=False).set_index('sampleID')
    samples=[s for s in expr.columns if s in clin.index and str(clin.loc[s,'gender']).upper() in ('FEMALE','MALE')
             and s[13:15] in ('01','11')]
    # one sample per patient per type: keep first
    seen=set(); keep=[]
    for s in samples:
        key=(s[:12],s[13:15])
        if key not in seen: seen.add(key); keep.append(s)
    samples=keep
    Y=expr[samples].to_numpy(float); genes=expr.index.to_numpy()
    keep=Y.std(1)>0; Y=Y[keep]; genes=genes[keep]
    tumor=np.array([s[13:15]=='01' for s in samples],float)
    female=np.array([str(clin.loc[s,'gender']).upper()=='FEMALE' for s in samples],float)
    n=len(samples)
    counts={'cancer':c,'n':n,'tumor_female':int(((tumor==1)&(female==1)).sum()),
            'tumor_male':int(((tumor==1)&(female==0)).sum()),
            'normal_female':int(((tumor==0)&(female==1)).sum()),
            'normal_male':int(((tumor==0)&(female==0)).sum())}
    results={}
    # ignore
    b,se,p=ols(Y,np.column_stack([np.ones(n),tumor])); results['ignore']=de_table(genes,b[:,1],se[:,1],p[:,1])
    # adjust
    b,se,p=ols(Y,np.column_stack([np.ones(n),tumor,female])); results['adjust']=de_table(genes,b[:,1],se[:,1],p[:,1])
    sexcoef=de_table(genes,b[:,2],se[:,2],p[:,2])
    # interaction: average tumour effect = b_tumor + 0.5*b_interaction
    X=np.column_stack([np.ones(n),tumor,female,tumor*female]); b,se,p=ols(Y,X)
    XtX_inv=np.linalg.pinv(X.T@X); contrast=np.array([0,1,0,0.5])
    avg=b@contrast; avg_se=np.sqrt(((Y-(X@b.T).T)**2).sum(1)/(n-4)*(contrast@XtX_inv@contrast))
    avg_p=2*stats.t.sf(np.abs(avg/avg_se),n-4); results['interaction']=de_table(genes,avg,avg_se,avg_p)
    inter=de_table(genes,b[:,3],se[:,3],p[:,3])
    # stratified meta
    effs=[]; ses=[]
    for f in (1.,0.):
        m=female==f; bb,ss,pp=ols(Y[:,m],np.column_stack([np.ones(m.sum()),tumor[m]]))
        effs.append(bb[:,1]); ses.append(ss[:,1])
    w=[1/s**2 for s in ses]; meta=(effs[0]*w[0]+effs[1]*w[1])/(w[0]+w[1]); meta_se=np.sqrt(1/(w[0]+w[1]))
    meta_p=2*stats.norm.sf(np.abs(meta/meta_se)); results['stratified']=de_table(genes,meta,meta_se,meta_p)
    # female vs male within tumours (resource catalogue)
    m=tumor==1; bb,ss,pp=ols(Y[:,m],np.column_stack([np.ones(m.sum()),female[m]]))
    fm=de_table(genes,bb[:,1],ss[:,1],pp[:,1]); fm.insert(0,'cancer',c); catalog.append(fm)
    for name,tab in results.items():
        sig=tab[(tab.fdr<0.05)&(tab.log2FC.abs()>1)]
        summary.append({**counts,'strategy':name,'de_genes':len(sig),
                        'interaction_fdr05':int((inter.fdr<0.05).sum()) if name=='interaction' else np.nan})
        tab.to_csv(RES/f'{c}_{name}_de.csv',index=False)
    ref=results['adjust']; refsig=set(ref[(ref.fdr<0.05)&(ref.log2FC.abs()>1)].gene)
    for name,tab in results.items():
        sig=set(tab[(tab.fdr<0.05)&(tab.log2FC.abs()>1)].gene)
        top_ref=set(ref.reindex(ref.p.nsmallest(100).index).gene); top=set(tab.reindex(tab.p.nsmallest(100).index).gene)
        overlaps.append({'cancer':c,'strategy':name,
            'jaccard_vs_adjust':len(sig&refsig)/len(sig|refsig) if sig|refsig else 1,
            'spearman_log2fc_vs_adjust':stats.spearmanr(tab.log2FC,ref.log2FC,nan_policy='omit').statistic,
            'top100_overlap_vs_adjust':len(top&top_ref),
            'sign_flips_among_adjust_sig':int((np.sign(tab.set_index('gene').loc[list(refsig),'log2FC'])!=
                np.sign(ref.set_index('gene').loc[list(refsig),'log2FC'])).sum()) if refsig else 0})
    # positive controls in female-vs-male tumour DE
    pc=fm[fm.gene.isin(SEX_GENES)].copy(); pc.to_csv(RES/f'{c}_sex_gene_controls.csv',index=False)
    print(c,counts)
pd.DataFrame(summary).to_csv(RES/'benchmark_summary.csv',index=False)
pd.DataFrame(overlaps).to_csv(RES/'strategy_agreement.csv',index=False)
cat=pd.concat(catalog); cat.to_csv(RES/'sex_biased_genes_catalogue.csv',index=False)
sig=cat[(cat.fdr<0.05)&(cat.log2FC.abs()>0.5)]
sig.to_csv(RES/'sex_biased_genes_significant.csv',index=False)
print(cat.groupby('cancer').apply(lambda d: int(((d.fdr<0.05)&(d.log2FC.abs()>0.5)).sum())))
print('done')
