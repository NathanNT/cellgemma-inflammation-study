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
CSS=(HERE/'manuscript.css').read_text(encoding='utf-8')


def chart():
    with (ROOT/'data/joint_culture.csv').open() as f:
        rows=list(csv.DictReader(f))
    fig,axes=plt.subplots(1,2,figsize=(6.55,2.65),sharex=True)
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
        ax.set_yticks(range(6),donors,fontsize=9)
        ax.set_ylim(5.5,-.5)
        ax.set_xlim(-1,58)
        ax.set_xticks([1,15,30,45,56])
        ax.tick_params(axis='both',labelsize=9,length=0)
        ax.set_axisbelow(True)
        ax.grid(axis='x',alpha=.21)
        ax.spines[['left','top','right']].set_visible(False)
        ax.set_title(label,fontsize=10)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=2,frameon=False,fontsize=9)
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
        with story.write_with_links(lambda n,r:(box,box+(64,54,-64,-57),None)) as tmp:
            assert len(tmp)==1, f'Section {i+1} overflows'
            doc.insert_pdf(tmp)
        page=doc[-1]
        heading=re.search(r'<h[12]>(.*?)</h[12]>',part)[1].replace('&nbsp;',' ').replace('<br>',' ')
        toc.append([1,heading,i+1])
        if i==1:
            y=max(b[3] for b in page.get_text('blocks'))+8
            assert 781-y>170, y
            with pymupdf.open(stream=chart(),filetype='pdf') as figure:
                page.show_pdf_page(pymupdf.Rect(64,y,box.width-64,min(781,y+190)),figure,0)
        page.insert_textbox(pymupdf.Rect(64,806,box.width-64,826),str(i+1),
                            align=pymupdf.TEXT_ALIGN_CENTER,fontsize=10,fontname='tiro',color=(.3,.34,.36))
    doc.set_toc(toc)
    doc.set_metadata({'title':'Testing CellGemma on human inflammatory responses','subject':'Independent evaluation of inflammatory perturbation prediction'})
    doc.save(HERE/'CellGemma_inflammation_study.pdf',garbage=4,deflate=True)


if __name__=='__main__':
    main()
