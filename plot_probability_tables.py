import numpy as np
import matplotlib.pyplot as plt

UT = np.genfromtxt('C:/Eric/git/ICM_LAVegMod/tables/mortality_EMERGENT.csv',skip_header=1,usecols=range(1,24),dtype='float',delimiter=',')
ptype = 'mortality'

#UT = np.genfromtxt('C:/Eric/git/ICM_LAVegMod/tables/establishment_EMERGENT.csv',skip_header=1,usecols=range(1,24),dtype='float',delimiter=',')
#ptype = 'establishment'

cat = 'C:/Eric/git/ICM_LAVegMod/CRMS_niche_statistics/LAVegMod_coverage_attributes_G710.csv'
outd = 'C:/Eric/git/ICM_LAVegMod/tables/units_ppt_m/G710'
plotlog = True

if plotlog:
    logflag = '.log'
else:
    logflag = ''

sals = []           # this will be the array of SAL values representing the percentiles in the original input UNIVERSAL table 
wlvs = []           # this will be the array of WLV values representing the percentiles in the original input UNIVERSAL table
ptiles = [0,0.01]
for p in range(5,100,5):
    ptiles.append(p/100)
ptiles.append(0.99)
ptiles.append(1)


            
sal_cols = range(8,17)
wlv_cols = range(17,26)

covs = np.genfromtxt(cat,skip_header=1,dtype='str',delimiter=',',usecols=[0])
grps = np.genfromtxt(cat,skip_header=1,dtype='int',delimiter=',',usecols=[5])
niche_pt = np.genfromtxt(cat,dtype='str',delimiter=',',usecols=sal_cols)[0]
niche_sal = np.genfromtxt(cat,skip_header=1,dtype='float',delimiter=',',usecols=sal_cols)
niche_wlv = np.genfromtxt(cat,skip_header=1,dtype='float',delimiter=',',usecols=wlv_cols)


niche_p = []
for t in niche_pt:
    niche_p.append(float(t.split('_')[1])/100.0)


fig0,ax0= plt.subplots()
ax0.set_xlim(0,0.5)
ax0.set_ylim(0,35)
ax0.set_xlabel('Water level variability (m)')
ax0.set_ylabel('Salinity (ppt)')
fig0.suptitle('Probability of %s: All species'% (ptype))


for nc in range(0,len(covs)):
    
    sals = []           # this will be the array of SAL values representing the percentiles in the original input UNIVERSAL table 
    wlvs = []           # this will be the array of WLV values representing the percentiles in the original input UNIVERSAL table

    cov = covs[nc]
    grp = grps[nc]


    if grp in [4,5,6,7,9,10,11,12,13]:
    
        for p in ptiles:
            sals.append(np.interp(p,niche_p,niche_sal[nc]))
            wlvs.append(np.interp(p,niche_p,niche_wlv[nc]))

        fig,ax= plt.subplots()
        fig.colorbar(ax.pcolor(wlvs,sals,UT,cmap='coolwarm'),orientation='horizontal')#Greys
        ax0.pcolor(wlvs,sals,UT,cmap='coolwarm')#Greys
        ax.set_xlim(0,0.5)
        ax.set_ylim(0,35)
        if plotlog:
            ax.set_yscale('log')
            ax.set_ylim(0.01,35)
        ax.minorticks_on()
        ax.grid(True,which='both',linestyle='-',color='darkgray',alpha=0.5)
        ax.set_xlabel('Water level variability (m)')
        ax.set_ylabel('Salinity (ppt)')
        fig.suptitle('Probability of %s: %s' % (ptype,cov))
        plt.savefig('%s/png%s/%s_%s.png' % (outd,logflag,ptype,cov))

    with open('%s/csv/%s_%s.csv' % (outd,ptype,cov),mode='w') as oc:
        line = '%s_%s' % (ptype,cov)
        for wlv in wlvs:
            line = '%s,%0.3f' % (line,wlv)
        oc.write('%s\n' % line)
        for r in range(0,len(sals)):
            line = '%0.4f' % sals[r]
            for c in range(0,len(wlvs)):
                line = '%s,%0.4f' % (line,UT[r][c])
            oc.write('%s\n' % line)
            
