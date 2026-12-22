"""Read the two mean curves of Luo et al. Fig S2E in PDF coordinates."""
import ctypes
import numpy as np
import pypdfium2 as pdf

def extract(filename):
    doc=pdf.PdfDocument(filename)
    page=doc[5]
    out={}
    for obj in page.get_objects(filter=[2]):
        n=pdf.raw.FPDFPath_CountSegments(obj)
        if n not in (177,341) or obj.get_bounds()[1]>150:
            continue
        xy=[]
        for j in range(n):
            seg=pdf.raw.FPDFPath_GetPathSegment(obj,j)
            kind=pdf.raw.FPDFPathSegment_GetType(seg)
            x,y=ctypes.c_float(),ctypes.c_float()
            assert pdf.raw.FPDFPathSegment_GetPoint(seg,ctypes.byref(x),ctypes.byref(y))
            point=np.array(obj.get_matrix().on_point(x.value,y.value))
            if kind!=1:
                xy.append(point)
                control=[]
            else:
                control.append(point)
                if len(control)==3:
                    a=xy[-1]
                    b,c,d=control
                    for t in np.arange(1,21)/20:
                        xy.append((1-t)**3*a+3*t*(1-t)**2*b+3*t*t*(1-t)*c+t**3*d)
                    control=[]
        x,y=np.array(xy).T
        time=(x-306.81)/2.956
        rate=(y-113.28)/195.1 if n==177 else (y-68.59)/260.3
        grid=np.arange(-14,25.01,.01)
        assert min(time)<-13 and max(time)>24
        order=time.argsort()
        out[25 if n==177 else 75]=np.interp(grid,time[order],rate[order])
    return grid,out
