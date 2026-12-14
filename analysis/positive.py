"""Spatial curvature control with independently recomputed closed interior data."""
from pulse import future,initial,launch
from transit import save
from certify_pulse import certify,outward

H=2e-5


def compute():
    bounds=certify(True)
    save('positive-bounds.csv',[dict(quantity=k,bound=outward(v,k.endswith('_lower')))
                                for k,v in bounds.items()])
    table=[]
    for (bit,n,mass,noise),rows in launch(True):
        receiver=min(rows,key=lambda p:abs(p['a']-.035))
        s=rows[-1]
        mid=next(future(s,[0.],n=320))
        read=next(future(receiver,[3.77],n=160))
        e=initial(receiver)[0][0]
        values=dict(bit=bit,n=n,mass=mass,noise=noise,R_i=s['Ai'],R_end=s['A'],
                    sensor_A=read['A'],kappa_tan=read['kappa_tan'],
                    contrast=(e-H)/read['A']**2,rho_surface_t0=mid['rho'],
                    min_rho_exit=min(r['rho'] for r in rows),
                    max_DK=max(abs(initial(p)[0][3]) for p in rows))
        table.append(values)
    save('positive.csv',table)
    return table


if __name__=='__main__':
    for row in compute():
        print(*(row[key] for key in ['bit','n','noise','mass','contrast','rho_surface_t0']))
