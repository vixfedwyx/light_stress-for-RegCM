from pathlib import Path
import csv
import hashlib
import json

import numpy as np
from netCDF4 import Dataset
from scipy.spatial import cKDTree

OUT = Path(__file__).resolve().parent
P = OUT.parent
ROOT = P.parent
ORIGINAL = P / '背景合并图/new-sp1-面积汇总-LUE0.1-PAR20-模式输入/model_input'
INPUT = OUT / 'model_input'
SOURCE = OUT / 'source'
INPUT.mkdir(exist_ok=True)
SOURCE.mkdir(exist_ok=True)
C_LO, C_HI = 1 / 1.44, 1 / 1.24
R_LO, R_HI = 0.2768177390098572, 2.744470810890198
BETA = np.log(2) / np.log(R_HI)

def read(ds, key):
    return np.ma.asarray(ds[key][:], dtype=float).filled(np.nan)

target = np.load(P / 'LUE-AREA-AGGREGATION-AUDIT/area_weights.npz')['model_flat_indices']
with np.load(P / 'NEW-LUE-BIAS-AREA-AGGREGATED/cache/area_observations_full_year.npz') as obs:
    par_obs = obs['par_obs']
    apar_obs = obs['apar_obs']
with Dataset(P / 'NEW-LUE-BIAS-CORRECTED/cache/sim_monthly_inputs.nc') as sim:
    yyyymm = np.asarray(sim['yyyymm'][:])
    assert np.array_equal(yyyymm, [y*100+m for y in range(2001,2019) for m in range(1,13)])
    lat, lon = read(sim, 'lat'), read(sim, 'lon')

    def monthly(key):
        return read(sim, key).reshape(216, -1)[:, target]

    par_sim = monthly('par_sim')
    apar_sim = monthly('fsdsvd')*monthly('fabd_vis') + monthly('fsdsvi')*monthly('fabi_vis')

with np.errstate(invalid='ignore', divide='ignore'):
    fpar_sim, fpar_obs = apar_sim/par_sim, apar_obs/par_obs
    ratio_fpar = fpar_sim/fpar_obs
eligible = (np.isfinite(ratio_fpar) & (par_sim >= 20) & (par_obs >= 20) &
            (fpar_sim > 0) & (fpar_sim <= 1) & (fpar_obs > 0) & (fpar_obs <= 1))
xy = np.c_[lat.ravel(), lon.ravel()]
flat = np.flatnonzero(np.isfinite(xy).all(axis=1))
tree = cKDTree(xy[flat])
c_fields, n_fields, r_fields = [], [], []
manifest = {}
for k, lower in enumerate(range(60, 160, 20), start=1):
    paired = eligible & (par_sim >= lower) & (par_sim < lower+20)
    paired = paired.reshape(18, 12, -1)
    samples = ratio_fpar.reshape(18, 12, -1)
    count = paired.sum(axis=0)
    masked = np.ma.array(samples, mask=~paired)
    med = np.ma.median(masked, axis=0).filled(np.nan)
    name = f'light_stress_pft12_bin{k}.nc'
    src, dst = ORIGINAL/name, INPUT/name
    tmp = dst.with_suffix('.tmp')
    with Dataset('memory', memory=src.read_bytes()) as old, Dataset(tmp, 'w', format='NETCDF4') as new:
        new.setncatts({a: old.getncattr(a) for a in old.ncattrs()})
        new.setncattr('fpar_source', 'Paired actual year-month FPAR; sim1 PAR assigns bin; no GPP screening')
        for dim, item in old.dimensions.items():
            new.createDimension(dim, len(item))
        for key, orig in old.variables.items():
            fill = {'fill_value': orig._FillValue} if '_FillValue' in orig.ncattrs() else {}
            var = new.createVariable(key, orig.datatype, orig.dimensions, zlib=orig.ndim > 1, **fill)
            var.setncatts({a: orig.getncattr(a) for a in orig.ncattrs() if a != '_FillValue'})
            var[:] = orig[:]
        dist, idx = tree.query(np.c_[read(old, 'lat'), read(old, 'lon')])
        assert dist.max()<1e-5 and len(np.unique(idx))==len(idx)
        native = flat[idx]
        old['LIGHT_STRESS'].set_auto_maskandscale(False)
        r = np.asarray(old['LIGHT_STRESS'][:,12,:])
        mapped_c = np.full((12, lat.size), np.nan)
        mapped_c[:,target] = med
        mapped_n = np.zeros((12,lat.size), dtype=np.int16)
        mapped_n[:,target] = count
        c = np.where(r>0, mapped_c[:,native], np.nan)
        assert np.all((~np.isfinite(c)) | (c>0))
        values = np.zeros(new['LIGHT_STRESS'].shape, dtype=np.float32)
        values[:,12,:] = np.where(np.isfinite(c), c, 0)
        var = new.createVariable('FPAR_RATIO', 'f4', ('nmon','lsmpft','gridcell'), zlib=True, fill_value=np.float32(0))
        var.long_name = 'median of paired sim1 to observed FPAR ratios, conditional on sim1 PAR'
        var.units = '1'
        var[:] = values
        n = np.where(np.isfinite(c), mapped_n[:,native], 0)
        new.createVariable('n_fpar_pairs','i2',('nmon','gridcell'),zlib=True)[:] = n
    with Dataset('memory', memory=src.read_bytes()) as old, Dataset(tmp) as new:
        for key in old.variables:
            old[key].set_auto_maskandscale(False)
            new[key].set_auto_maskandscale(False)
            assert np.array_equal(old[key][:],new[key][:],equal_nan=True), key
        new['FPAR_RATIO'].set_auto_maskandscale(False)
        assert np.array_equal(new['FPAR_RATIO'][:],values)
        assert np.all((values[:,12,:]>0)==(n>0))
    tmp.replace(dst)
    manifest[name] = {'original_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),
                      'candidate_sha256':hashlib.sha256(dst.read_bytes()).hexdigest(),
                      'positive_R':int((r>0).sum()),'paired_FPAR':int(np.isfinite(c).sum())}
    for vals, fields in [(c,c_fields),(n,n_fields),(r,r_fields)]:
        tmp_field=np.full((12,lat.size),np.nan)
        tmp_field[:,native]=vals
        fields.append(tmp_field.reshape((12,)+lat.shape))

def replace(text, old, new):
    assert text.count(old)==1, old
    return text.replace(old, new)

original_source = ROOT/'model/3-gai2'
name = 'mod_clm_staticecosysdyn.F90'
s = (original_source/name).read_text(encoding='utf-8-sig')
s = replace(s, '  contains', '  real(rk8), allocatable :: mfp_ratio(:,:,:)  ! PFT, PAR bin, adjacent month\n\n  contains')
s = replace(s, '              mlight_stress2t_all_bins(begp:endp, n_par_bins, 2), stat=ier)', 
    '              mlight_stress2t_all_bins(begp:endp, n_par_bins, 2), &\n              mfp_ratio(begp:endp, n_par_bins, 2), stat=ier)')
s = replace(s, '      allocate(mlight_stress2t_all_bins(begp:endp, n_par_bins, 2), stat=ier)',
    '      allocate(mlight_stress2t_all_bins(begp:endp, n_par_bins, 2), &\n               mfp_ratio(begp:endp, n_par_bins, 2), stat=ier)')
s = replace(s, '    mlight_stress2t_all_bins(:,:,:) = 0.0_rk8  ! Default: no adjustment',
    '    mlight_stress2t_all_bins(:,:,:) = 0.0_rk8  ! Default: no adjustment\n    mfp_ratio = 0.0_rk8')
s = replace(s, '      mlight_stress2t_all_bins(:,:,:) = 0.0_rk8\n      write',
    '      mlight_stress2t_all_bins(:,:,:) = 0.0_rk8\n      mfp_ratio = 0.0_rk8\n      write')
start = s.index('  subroutine readMonthlyLightStressForBin(')
end = s.index('  end subroutine readMonthlyLightStressForBin',start)
reader = s[start:end]
reader = replace(reader, ':: mlight_stress', ':: mlight_stress, canopy_ratio\n    logical :: has_fpar_ratio')
reader = replace(reader, 'allocate(mlight_stress(begg:endg, 0:numpft), stat=ier)',
    'allocate(mlight_stress(begg:endg, 0:numpft), canopy_ratio(begg:endg, 0:numpft), stat=ier)')
reader = replace(reader, '    call clm_openfile(filename, ncid)',
    "    call clm_openfile(filename, ncid)\n    has_fpar_ratio = clm_check_var(ncid, 'FPAR_RATIO')\n    mfp_ratio(:,bin_idx,:) = 0.0_rk8")
reader = replace(reader, "      call clm_readvar(ncid, 'LIGHT_STRESS', mlight_stress, gcomm_gridcell, months(k))",
    """      call clm_readvar(ncid, 'LIGHT_STRESS', mlight_stress, gcomm_gridcell, months(k))
      canopy_ratio = 0.0_rk8
      if (has_fpar_ratio) then
        call clm_readvar(ncid, 'FPAR_RATIO', canopy_ratio, gcomm_gridcell, months(k))
      end if""")
reader = replace(reader, '            mlight_stress2t_all_bins(p, bin_idx, k) = mlight_stress(g, 12)',
    """            mlight_stress2t_all_bins(p, bin_idx, k) = mlight_stress(g, 12)
            ! With a valid R and unavailable FPAR, retain the original LUE response.
            mfp_ratio(p, bin_idx, k) = 1.0_rk8
            if (valid_light_stress(canopy_ratio(g,12))) mfp_ratio(p, bin_idx, k) = canopy_ratio(g,12)""")
reader = replace(reader, 'deallocate(mlight_stress)', 'deallocate(mlight_stress, canopy_ratio)')
s = s[:start]+reader+s[end:]
s = replace(s, 'function getLightStressForBin(p, par_value, timwt_local) result(light_stress)',
    'function getLightStressForBin(p, par_value, timwt_local, fpar_ratio) result(light_stress)')
start=s.index('  function getLightStressForBin(')
t=s[start:]
t=replace(t,'    real(rk8) :: light_stress','    real(rk8), intent(out), optional :: fpar_ratio\n    real(rk8) :: light_stress')
t=replace(t,'    light_stress = 0.0_rk8','    light_stress = 0.0_rk8\n    if (present(fpar_ratio)) fpar_ratio = 1.0_rk8')
t=replace(t,'                   mlight_stress2t_all_bins(p, bin_idx, 2), timwt_local)',
    """                   mlight_stress2t_all_bins(p, bin_idx, 2), timwt_local)
    if (present(fpar_ratio) .and. valid_light_stress(light_stress)) then
      fpar_ratio = interpolate_light_stress(mfp_ratio(p, bin_idx, 1), mfp_ratio(p, bin_idx, 2), timwt_local)
    end if""")
(SOURCE/name).write_text(s[:start]+t,encoding='utf-8')

name = 'mod_clm_cnallocation.F90'
s = (original_source/name).read_text(encoding='utf-8-sig')
s = replace(s,'  ! Time step counter for skipping first timestep',
    '''  ! Sensitivity anchors from the range of fenced-grassland MODIS C6 FPAR overestimation
  ! reported by Fu and Wu (2017). They are uncertainty scales, not universal thresholds.
  real(rk8), parameter :: fpar_ratio_low = 1.0_rk8 / 1.44_rk8
  real(rk8), parameter :: fpar_ratio_high = 1.0_rk8 / 1.24_rk8
  ! Time step counter for skipping first timestep''')
s = replace(s,'    real(rk8) light_stress !light stress factor from monthly data',
    '    real(rk8) light_stress, fpar_ratio ! Paired LUE and canopy absorption ratios')
s = replace(s,'light_stress = getLightStressForBin(p, par_total, timwt_local)',
    'light_stress = getLightStressForBin(p, par_total, timwt_local, fpar_ratio)')
s = replace(s,'''              light_stress = max(light_bias_min, min(light_bias_max, light_stress))
              f1_new = f1 * light_stress**light_bias_exponent''',
    '              f1_new = f1 * light_allocation_multiplier(light_stress, fpar_ratio)')
needle='  end module mod_clm_cnallocation'
if needle not in s:
    needle='end module mod_clm_cnallocation'
s=replace(s,needle,'''  pure real(rk8) function light_allocation_multiplier(lue_ratio, canopy_ratio) result(multiplier)
    real(rk8), intent(in) :: lue_ratio, canopy_ratio
    real(rk8) :: log_lue, log_canopy, weight

    log_lue = log(max(light_bias_min, min(light_bias_max, lue_ratio)))
    if (.not. valid_light_stress(canopy_ratio) .or. canopy_ratio >= fpar_ratio_high) then
      multiplier = exp(light_bias_exponent * log_lue)
      return
    end if

    ! Where light interception is low, favor the stronger leaf-directed signal.
    ! Blend in log-ratio space so the response stays continuous at R=1 and both anchors.
    weight = max(0.0_rk8, (canopy_ratio - fpar_ratio_low) / (fpar_ratio_high - fpar_ratio_low))
    log_canopy = log(max(light_bias_min, canopy_ratio))
    multiplier = exp(light_bias_exponent * (weight * log_lue + (1.0_rk8 - weight) * min(log_lue, log_canopy)))
  end function light_allocation_multiplier

'''+needle)
(SOURCE/name).write_text(s,encoding='utf-8')

with Dataset('memory',memory=(P/'GPP/LUEBIAS-2/GPP计算缓存.nc').read_bytes()) as d:
    for key, value in [('lat',lat),('lon',lon)]:
        assert np.allclose(read(d,key),value,equal_nan=True)
    scope = read(d,'common_valid_mask')==1
    bias, gain = read(d,'bias_sim1'), read(d,'improvement')
par = np.full((12,lat.size),np.nan)
par[:,target]=np.ma.mean(np.ma.masked_invalid(par_sim.reshape(18,12,-1)),axis=0).filled(np.nan)
par=par.reshape((12,)+lat.shape)
r,c,n=np.full((3,)+par.shape,np.nan)
for k,low in enumerate(range(60,160,20)):
    q=(par>=low)&(par<low+20)
    r[q],c[q],n[q]=r_fields[k][q],c_fields[k][q],n_fields[k][q]
valid=r>0
logr=np.log(np.clip(np.where(valid,r,1),R_LO,R_HI))
cc=np.where(c>0,c,1)
w=np.clip((cc-C_LO)/(C_HI-C_LO),0,1)
logs=w*logr+(1-w)*np.minimum(logr,np.log(np.maximum(R_LO,cc)))
lo=np.where(np.isin(np.arange(1,13),[5,6,7,8,9]),.5,.85)[:,None,None]
hi=np.where(np.isin(np.arange(1,13),[5,6,7,8,9]),2.,1.15)[:,None,None]
base=np.clip(np.exp(BETA*logr),lo,hi)
candidate=np.clip(np.exp(BETA*logs),lo,hi)
assert np.allclose(base[~(c>0)],candidate[~(c>0)])
assert np.all(candidate <= base + 1e-12)
changed=candidate<base-1e-12
cross=(base>1+1e-12)&(candidate<1-1e-12)
rows=[]
for m in range(4,11):
    q=scope[m]
    east_low=q&(lon>=95)&(bias[m]<0)
    rows.append(dict(month=m+1, n=int(q.sum()), paired_FPAR=int((q&(c[m]>0)).sum()),
        lower_f1=int((q&changed[m]).sum()), R_gt1_to_f1_lt1=int((q&cross[m]).sum()),
        lower_f1_existing_worse_gt10=int((q&changed[m]&(gain[m]<-10)).sum()),
        lower_f1_existing_better_gt10=int((q&changed[m]&(gain[m]>10)).sum()),
        east_low_existing_worse_gt10=int((east_low&(gain[m]<-10)).sum()),
        east_low_worse_lower_f1=int((east_low&(gain[m]<-10)&changed[m]).sum()),
        east_low_worse_R_gt1_to_f1_lt1=int((east_low&(gain[m]<-10)&cross[m]).sum()),
        changed_with_single_FPAR_pair=int((q&changed[m]&(n[m]==1)).sum())))
with (OUT/'离线逐月核验.csv').open('w',encoding='utf-8-sig',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
(OUT/'输入校验.json').write_text(json.dumps(manifest,indent=2),encoding='utf8')
print(json.dumps(rows,indent=2))
