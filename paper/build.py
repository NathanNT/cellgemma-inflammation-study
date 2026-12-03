"""Build the manuscript from its English text and the paired culture measurements."""
import csv
import io
import re
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pymupdf

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
CSS="""body{font-family:serif;font-size:10.8pt;line-height:1.22;color:#18242a}
h1{font-size:26pt;line-height:1.07;margin:12pt 0 2pt}h2{font-size:18pt;margin:6pt 0 8pt}
h3{font-size:13pt;margin:10pt 0 4pt}.subtitle{font-size:14pt;color:#405057;margin:3pt 0 17pt}
.kicker{font-family:sans-serif;font-size:8pt;letter-spacing:1pt;color:#304d57}
p{margin:6pt 0}table{width:100%;border-collapse:collapse;font-family:sans-serif;font-size:9pt}
th,td{text-align:left;padding:4pt;border-bottom:0.5pt solid #aeb9bc}th{background-color:#eaf0f1}
a{color:#14536a}.code{font-family:monospace;font-size:8.5pt}"""


def chart():
    with (ROOT/'data/joint_culture.csv').open() as f:
        rows=list(csv.DictReader(f))
    fig,axes=plt.subplots(1,2,figsize=(7.1,2.4),sharex=True)
    for ax,tissue,label in zip(axes,['HAC','SF'],['Articular chondrocytes','Synovial fibroblasts']):
        donors=sorted({r['donor'] for r in rows if r['cell_type']==tissue})
        for i,u in enumerate(donors):
            ds=[r for r in rows if r['donor']==u]
            row=next(r for r in ds if r['gene']=='IL6')
            def rank(key):
                v=float(row[key])
                vals=[float(r[key]) for r in ds]
                return 1+sum(x>v for x in vals)+(vals.count(v)-1)/2
            a,b=rank('observed_A_minus_F'),rank('score_A_minus_F')
            ax.plot([a,b],[i,i],color='#abb6bc',lw=1,zorder=1)
            ax.plot(a,i,'o',color='#136457',ms=5,label='Observed RNA' if i==0 else '')
            ax.plot(b,i,'D',color='#9a442b',ms=4.5,label='Targeted score' if i==0 else '')
        ax.set_yticks(range(6),donors,fontsize=8)
        ax.set_ylim(5.5,-.5)
        ax.set_xlim(-1,58)
        ax.set_xticks([1,15,30,45,56])
        ax.tick_params(axis='both',labelsize=8,length=0)
        ax.set_axisbelow(True)
        ax.grid(axis='x',alpha=.21)
        ax.spines[['left','top','right']].set_visible(False)
        ax.set_title(label,fontsize=10)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=2,frameon=False,fontsize=8)
    fig.subplots_adjust(left=.1,right=.98,bottom=.24,top=.84,wspace=.31)
    f=io.BytesIO()
    fig.savefig(f,format='pdf')
    plt.close(fig)
    return f.getvalue()


def main():
    sections=re.findall('<section>(.*?)</section>',(HERE/'manuscript.html').read_text(encoding='utf-8'),re.S)
    doc=pymupdf.open()
    box=pymupdf.paper_rect('a4')
    toc=[]
    for i,part in enumerate(sections):
        story=pymupdf.Story(html=part,user_css=CSS)
        with story.write_with_links(lambda n,r:(box,box+(49,46,-49,-44),None)) as tmp:
            assert len(tmp)==1, f'Section {i+1} overflows'
            doc.insert_pdf(tmp)
        page=doc[-1]
        heading=re.search(r'<h[12]>(.*?)</h[12]>',part)[1].replace('&nbsp;',' ')
        toc.append([1,heading,i+1])
        if i==1:
            y=max(b[3] for b in page.get_text('blocks'))+8
            assert 790-y>130, y
            with pymupdf.open(stream=chart(),filetype='pdf') as figure:
                page.show_pdf_page(pymupdf.Rect(48,y,547,min(790,y+169)),figure,0)
        if i:
            page.insert_text((50,28),'CELLGEMMA AND HUMAN INFLAMMATORY RESPONSES',fontsize=8,color=(.25,.33,.36))
        page.draw_line((50,806),(545,806),color=(.72,.75,.76),width=.45)
        page.insert_text((50,821),'Research manuscript for scientific review  |  3 December 2026',fontsize=8,color=(.26,.32,.34))
        page.insert_text((515,821),f'{i+1} / {len(sections)}',fontsize=8)
    doc.set_toc(toc)
    doc.set_metadata({'title':'Testing CellGemma on human inflammatory responses','subject':'Independent evaluation of inflammatory perturbation prediction'})
    doc.save(HERE/'CellGemma_inflammation_study.pdf',garbage=4,deflate=True)


if __name__=='__main__':
    main()
