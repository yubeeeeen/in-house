#!/usr/bin/env python3
"""Recirculation length behind a circular cylinder (D = 1, centre at the origin) on an O-grid.

usage: recirculation_length.py OUTPUT_cells.csv
u is interpolated to the wake axis (y = 0) between the i-lines on either side of it (first and last
i-line of the O-grid made by make_grids.py annulus), and L/D is where u changes sign, minus the radius.
"""
import csv,collections,sys
rows=list(csv.DictReader(open(sys.argv[1]))); ni=max(int(r['i']) for r in rows)+1
L=collections.defaultdict(dict)
for r in rows: L[int(r['i'])][int(r['j'])]=(float(r['x']),float(r['y']),float(r['u']))
a,b=ni-1,0; xs=[]
for j in sorted(L[a]):
    (xa,ya,ua),(xb,yb,ub)=L[a][j],L[b][j]; w=ya/(ya-yb); xs.append((xa+w*(xb-xa), ua+w*(ub-ua)))
for (x0,u0),(x1,u1) in zip(xs,xs[1:]):
    if u0<0<=u1: print('L/D %.4f'%(x0+(x1-x0)*(-u0)/(u1-u0)-0.5)); break
