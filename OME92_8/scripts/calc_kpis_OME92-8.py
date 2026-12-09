"""KPIs from fdaq/sdaq for the OME 92/8 SOI sweep (2026-12-09, group 56).
Same method as injection_sweep_OME12p5.m: pegging to measured p_int, sgolay(15) smoothing,
closed-loop IMEP, aROHR with gamma = 1.35, CA10/50/90 from cumulative aROHR (-30..60 deg),
SOI detected on the 200-cycle mean injector current (50 % of peak, -40..10 deg).
Output: ../data/others/OME92-8_kpis_from_raw.csv  (one row per dataset)"""
import glob, os, re
import numpy as np, pandas as pd
from scipy.signal import savgol_filter

here = os.path.dirname(os.path.abspath(__file__))
raw = os.path.join(here, '..', 'raw_data')
B, S, L, rc = 0.104, 0.085, 0.1365, 21.5
a = S/2; Vd = np.pi/4*B**2*S; Vc = Vd/(rc-1); gam = 1.35; N = 1500; NPC = 3600; dca = 0.2

def vol(ca):
    th = np.deg2rad(ca)
    return Vc + np.pi/4*B**2*(L + a - a*np.cos(th) - np.sqrt(L**2 - (a*np.sin(th))**2))

rows = []
for f in sorted(glob.glob(os.path.join(raw, '*', '*_fdaq.txt'))):
    folder = os.path.basename(os.path.dirname(f)); name = os.path.basename(f)
    soi = int(re.search(r'(?:SOI)?(\d+)(?:SOI)?_fdaq', name.replace(' ', '')).group(1)[-2:])
    exp_id = int(name.split('_')[1])
    d = np.loadtxt(f); d = d[np.all(np.isfinite(d), 1)]
    s = np.loadtxt(os.path.join(os.path.dirname(f), name.replace('_fdaq', '_sdaq'))); s = s[np.all(np.isfinite(s), 1)]
    nc = d.shape[0]//NPC; d = d[:nc*NPC]
    ca = d[:NPC, 0]; p = d[:, 1].reshape(nc, NPC).T; I = d[:, 2].reshape(nc, NPC).T
    sm = s.mean(0)  # fuel g/s | T_int | T_exh | p_int bar | air g/s
    iB = np.argmin(abs(ca + 180))
    p = p + (sm[3] - p[iB, :].mean())
    p = savgol_filter(p, 15, 2, axis=0)
    V = vol(ca)
    Vl = np.r_[V, V[0]]
    W = np.array([np.trapezoid(np.r_[p[:, j], p[0, j]]*1e5, Vl) for j in range(nc)])
    imep = W/Vd/1e5
    pm = p.mean(1)*1e5
    ar = gam/(gam-1)*pm*np.gradient(V, dca) + 1/(gam-1)*V*np.gradient(pm, dca)
    iC = np.where((ca >= -30) & (ca <= 60))[0]
    Q = np.concatenate([[0], np.cumsum((ar[iC][1:]+ar[iC][:-1])/2*dca)])
    imax = np.argmax(Q); imin = np.argmin(Q[:imax+1])
    XB = (Q - Q[imin])/(Q[imax] - Q[imin])
    def cax(x):
        k = np.where((XB >= x) & (np.arange(len(XB)) >= imin))[0][0]
        return ca[iC][k]
    iW = np.where((ca >= -40) & (ca <= 10))[0]
    Imean = I.mean(1); Im = Imean[iW] - np.median(Imean)
    thr = 0.5*Im.max(); k = np.where(Im > thr)[0][0]
    soi_det = np.interp(thr, Im[k-1:k+1], ca[iW][k-1:k+1])
    pmax_cyc = p.max(0)
    Pi = W.mean()*N/120/1e3
    rows.append(dict(folder=folder, file_fdaq=name, file_sdaq=name.replace('_fdaq', '_sdaq'), experiment_id=exp_id,
        SOI_deg_BTDC=soi, n_cycles=nc,
        sdaq_mdot_fuel_gps=sm[0], sdaq_T_int_C=sm[1], sdaq_T_exh_C=sm[2], sdaq_p_int_bar=sm[3], sdaq_mdot_air_gps=sm[4],
        calc_IMEP_bar=imep.mean(), calc_COV_IMEP_pct=100*imep.std(ddof=1)/imep.mean(),
        calc_P_i_kW=Pi, calc_isfc_gpkWh=sm[0]*3600/Pi,
        calc_CA10_deg=cax(0.1), calc_CA50_deg_ATDC=cax(0.5), calc_CA90_deg=cax(0.9),
        calc_Pmax_meancycle_bar=pm.max()/1e5, calc_Pmax_cyclemean_bar=pmax_cyc.mean(), calc_CA_Pmax_deg=ca[np.argmax(pm)],
        calc_SOI_detected_deg_ATDC=soi_det, calc_ign_delay_deg=cax(0.1)-soi_det))
    print(folder, soi, round(imep.mean(), 3))
out = pd.DataFrame(rows).sort_values(['folder', 'SOI_deg_BTDC'])
os.makedirs(os.path.join(here, '..', 'data', 'others'), exist_ok=True)
out.to_csv(os.path.join(here, '..', 'data', 'others', 'OME92-8_kpis_from_raw.csv'), index=False, float_format='%.4f')
print(out[['folder','SOI_deg_BTDC','experiment_id','calc_IMEP_bar','calc_COV_IMEP_pct','calc_CA50_deg_ATDC','calc_Pmax_meancycle_bar','calc_SOI_detected_deg_ATDC','sdaq_mdot_fuel_gps','sdaq_mdot_air_gps']].to_string())
