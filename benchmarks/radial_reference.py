"""Independent gnomonic GEOS intersection for tilted, crossed radial facets."""
import numpy as np
from shapely.geometry import Polygon

from os_physics._partition_radial import overlap


def check():
    xy = np.array([[-.3,-.4],[.9,-.3],[.65,.95],[-.1,.5]])
    def patch(depth,ids):
        tri = (np.column_stack((xy,np.ones(4)))*np.array(depth)[:,None])[ids]
        normals = np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
        return dict(polygons=[Polygon(t) for t in xy[ids]],tri=tri,n=normals/np.linalg.norm(normals,axis=1)[:,None],material=["A"]*2)
    a = patch([1.,1.8,.9,1.7],[[0,1,2],[2,3,0]])
    b = patch([.8,1.15,.73,1.2],[[0,1,3],[1,2,3]])
    rows = overlap(a,b,np.zeros(3),[(1.,None)])
    error = 0.
    for i,s in enumerate(a["tri"]):
        for j,t in enumerate(b["tri"]):
            left,right = a["polygons"][i],b["polygons"][j]
            ring = np.array(left.intersection(right).exterior.coords)
            rays = np.column_stack((ring,np.ones(len(ring))))
            for table,plane,n in zip(rows,(s,t),(a["n"][i],b["n"][j])):
                points = rays*((plane[0] @ n)/(rays @ n))[:,None]
                area = np.linalg.norm(np.cross(points[:-1],points[1:]).sum(axis=0))/2
                reported = sum(v for row in table[3*j:3*j+3]
                               for k,v in row.items() if k//3==i)
                error = max(error,abs(reported-area))
    return float(error)


if __name__=="__main__":
    print(check())
