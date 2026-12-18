"""Pair corresponding landmarks on two single-plane core images and save an affine map."""
import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import affine_transform


def fit(query, reference):
    """Least-squares query-to-reference map, using raw, zero-based pixel centers."""
    q, r = (np.asarray(v,dtype=float) for v in (query,reference))
    if q.shape != r.shape or q.ndim != 2 or q.shape[1]!=2 or len(q)<3:
        raise ValueError('Place at least three complete landmark pairs.')
    for v in (q,r):
        if not np.isfinite(v).all() or np.linalg.matrix_rank(np.c_[v,np.ones(len(v))])<3:
            raise ValueError('Choose non-collinear landmarks.')
    matrix = np.eye(3)
    matrix[:2] = (np.linalg.pinv(np.c_[q,np.ones(len(q))]) @ r).T
    if np.linalg.matrix_rank(matrix)<3:
        raise ValueError('Degenerate fit. Check landmark order.')
    return matrix


def channel(path):
    with Image.open(path) as im:
        if getattr(im,'n_frames',1)!=1:
            raise ValueError('Export a single shared channel at the desired scale first.')
        array = np.asarray(im.convert('L') if im.mode in ('P','RGB','RGBA','CMYK') else im,dtype=float)
    if array.ndim!=2 or not np.isfinite(array).all():
        raise ValueError('Expected a finite 2D image.')
    low,high = np.percentile(array,[1,99.8])
    if low==high:
        low,high=array.min(),array.max()
    if low==high:
        raise ValueError('Uniform image.')
    return np.clip((array-low)/(high-low),0,1)


def overlay(ref, query, matrix):
    """The resampler expects output-to-input in row/column order."""
    inverse = np.linalg.inv(matrix)[[1,0,2]][:,[1,0,2]]
    warped = affine_transform(query,inverse,output_shape=ref.shape,order=1)
    return np.dstack([warped,ref,warped])


def export(destination, names, reference, query):
    matrix = fit(query,reference)
    record={'barcode:reference':names[0], 'barcode:query':names[1],
            'coordinates:reference':reference, 'coordinates:query':query,
            'matrix':matrix.tolist(),'direction':'query-to-reference',
            'units':'pixels','origin':'zero-based pixel centers'}
    with Path(destination).open('x') as f:
        json.dump(record,f,indent=2,allow_nan=False)


class Reviewer:
    def __init__(self, ref, query, names, destination):
        import matplotlib.pyplot as plt
        from matplotlib.widgets import Button
        self.names, self.dest = names,destination
        self.ref,self.query = ref,query
        self.history=[]
        self.fig, self.axes = plt.subplots(1,3,figsize=(12,5.6),facecolor='#f6f8fa')
        self.fig.subplots_adjust(left=.035,right=.965,bottom=.19,top=.79,wspace=.07)
        self.fig.text(.035,.902,'LUMINA   /   Landmark review',fontsize=17,weight='bold',color='#10394a')
        self.fig.text(.965,.91,'Reference in green     •     Query in magenta',ha='right',color='#395967')
        self.status=self.fig.text(.035,.082,'',color='#15384b',fontsize=10)
        self.buttons=[]
        for left,label,action in [(.67,'Undo',self.undo),(.77,'Reset',self.reset),(.87,'Export',self.save)]:
            button=Button(self.fig.add_axes([left,.052,.09,.09]),label,color='#dceeea',hovercolor='#a1dbcf')
            button.on_clicked(action)
            self.buttons.append(button)
        for i,arr in enumerate([ref,query]):
            self.axes[i].imshow(arr,cmap='gray',vmin=0,vmax=1)
            self.axes[i].set_title(['Reference','Query'][i],loc='left')
        for ax in self.axes:
            ax.set_axis_off()
        self.preview=self.axes[2].imshow(overlay(ref,query,np.eye(3)))
        self.fig.canvas.mpl_connect('button_press_event',self.click)
        self.update()

    def points(self):
        return self.history[::2],self.history[1::2]

    def update(self):
        ref,q=self.points()
        for ax,pts in zip(self.axes,[ref,q]):
            for artist in list(ax.texts)+list(ax.lines):
                artist.remove()
            for i,(x,y) in enumerate(pts):
                color=['#54e4e0','#f8cb46','#ff8484','#bfa6ff'][i%4]
                ax.plot(x,y,'o',ms=9,mec=color,mfc='none',mew=1.8,scalex=False,scaley=False)
                ax.annotate(str(i+1),(x,y),xytext=(6,5),textcoords='offset points',color=color,weight='bold')
        k=len(q)
        msg=f'Pair {k+1}   •   Click '+('query' if len(ref)>k else 'reference')
        matrix=np.eye(3)
        fitted=False
        if k>=3:
            try:
                matrix=fit(q,ref[:k])
                fitted=True
                if len(ref)==k:
                    msg=f'{k} pairs fitted   •   Export or add another reference point'
            except ValueError as exc:
                msg=str(exc)
        self.preview.set_data(overlay(self.ref,self.query,matrix))
        self.axes[2].set_title('Affine preview' if fitted else 'Original overlay',loc='left')
        self.status.set_text(msg)
        self.fig.canvas.draw_idle()

    def click(self,event):
        toolbar=getattr(self.fig.canvas,'toolbar',None)
        if event.button!=1 or getattr(toolbar,'mode',None):
            return
        i=len(self.history)%2
        if event.inaxes is self.axes[i] and event.xdata is not None and event.ydata is not None:
            h,w=[self.ref,self.query][i].shape
            if 0<=event.xdata<w and 0<=event.ydata<h:
                self.history.append([float(event.xdata),float(event.ydata)])
                self.update()

    def undo(self,event):
        if self.history:
            self.history.pop()
        self.update()

    def reset(self,event):
        self.history.clear()
        self.update()

    def save(self,event):
        try:
            export(self.dest,self.names,*self.points())
            self.status.set_text('Saved '+self.dest.name)
        except FileExistsError:
            self.status.set_text('Output exists. Choose a new path on the next run.')
        except (OSError,ValueError) as exc:
            self.status.set_text(str(exc)[:72])
        self.fig.canvas.draw_idle()


def main():
    import matplotlib.pyplot as plt
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('reference',type=Path)
    p.add_argument('query',type=Path)
    p.add_argument('output',type=Path)
    args=p.parse_args()
    app=Reviewer(channel(args.reference),channel(args.query),
                 [args.reference.stem,args.query.stem],args.output)
    plt.show()


if __name__=='__main__':
    main()
