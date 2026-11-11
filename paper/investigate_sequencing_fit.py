"""Audit candidate explanations for the old sequencing constants, without changing fits.

Optional: --official-xls PATH verifies all CSV columns against NHGRI's spreadsheet.
No network access or Git mutation is performed.
"""
from pathlib import Path
import argparse
import hashlib
import io
import json
import subprocess
import sys
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from economic_dna.historical import load_observed_sequencing_costs
from paper.fitting import diagnostics, fit_sequencing


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--official-xls',type=Path)
    args=parser.parse_args()
    csv=pd.read_csv(ROOT/'data/Sequencing_Cost_Data_Table_May2022.csv',parse_dates=['Date'])
    source=load_observed_sequencing_costs()
    x,y=source.year.to_numpy(),source.sequencing_cost_usd_per_mb.to_numpy()
    report={'selected_fit':fit_sequencing(),'n_observations':len(csv),
            'dates':[str(csv.Date.min().date()),str(csv.Date.max().date())],
            'missing_values':int(csv.isna().sum().sum()),'all_costs_positive':bool(np.all(y>0))}
    if args.official_xls:
        pd.testing.assert_frame_equal(csv,pd.read_excel(args.official_xls),check_dtype=False)
        report['official_xls_all_columns_match']=True
        report['official_xls_sha256']=hashlib.sha256(args.official_xls.read_bytes()).hexdigest()
    variants={'fractional_calendar_year':x,'integer_calendar_year':csv.Date.dt.year.to_numpy(),
              'month_fraction':(csv.Date.dt.year+(csv.Date.dt.month-1)/12).to_numpy(),
              'elapsed_days_365_25':(csv.Date-csv.Date.min()).dt.days.to_numpy()/365.25+x[0]}
    methods=[]
    for label,xx in variants.items():
        slope,intercept=np.polyfit(xx-2011.5,np.log(y),1)
        # Scale original costs to avoid poor numerical conditioning in NLS.
        (a,k),_=curve_fit(lambda t,a,k:a*np.exp(-k*t),xx-xx[0],y/y[0],
                          p0=(1,.5),bounds=(0,np.inf),ftol=1e-13,xtol=1e-13,gtol=1e-13,max_nfev=10000)
        methods.append({'time_convention':label,'log_ols_lambda':float(-slope),
                        'log_ols_amplitude_2011_5':float(np.exp(intercept)),
                        'original_scale_nls_lambda':float(k),
                        'original_scale_nls_amplitude_2011_5':float(a*y[0]*np.exp(-k*(2011.5-xx[0])))})
    report['date_and_method_variants']=methods
    windows=[]
    for lo,hi in [(2001,2008),(2008,2023),(2010,2023),(2015,2023),(2001,2015),(2001,2020),(2001,2023)]:
        mask=(x>=lo)&(x<hi)
        slope,intercept=np.polyfit(x[mask]-2011.5,np.log(y[mask]),1)
        windows.append({'start_inclusive':lo,'end_exclusive':hi,'n':int(mask.sum()),
                        'lambda':float(-slope),'annual_decline_percent':float(100*-np.expm1(slope)),
                        'amplitude_2011_5':float(np.exp(intercept))})
    report['window_sensitivity']=windows
    candidates=[]
    for i in range(len(x)-5):
        for j in range(i+6,len(x)+1):
            slope,intercept=np.polyfit(x[i:j]-2011.5,np.log(y[i:j]),1)
            candidates.append({'start_date':str(csv.Date.iloc[i].date()),'end_date':str(csv.Date.iloc[j-1].date()),
                               'n':j-i,'lambda':float(-slope),'amplitude_2011_5':float(np.exp(intercept))})
    report['contiguous_windows_checked']=len(candidates)
    report['closest_window_to_old_lambda']=min(candidates,key=lambda row:abs(row['lambda']-.4791))
    report['windows_reproducing_rounded_old_constants']=[r for r in candidates if round(r['lambda'],4)==.4791 and round(r['amplitude_2011_5'],3)==35.036]
    report['genome_column_log_lambda']=float(-np.polyfit(x,np.log(csv['Cost per Genome']),1)[0])
    report['old_curve_diagnostics']=diagnostics(y,35.036*np.exp(-.4791*(x-2011.5)))
    report['old_lambda_annual_decline_percent']=float(100*-np.expm1(-.4791))
    report['log10_slope_converted_to_natural_log']=float(-np.polyfit(x,np.log10(y),1)[0]*np.log(10))
    try:
        git=['git','-c','safe.directory='+ROOT.as_posix()]
        raw=subprocess.check_output(git+['show','8749182:data/Sequencing_Cost_Data_Table_May2022.csv'],stderr=subprocess.DEVNULL)
        pd.testing.assert_frame_equal(csv,pd.read_csv(io.BytesIO(raw),parse_dates=['Date']),check_dtype=False)
        notebook=json.loads(subprocess.check_output(git+['show','8749182:Figures.ipynb'],stderr=subprocess.DEVNULL))
        cells=[''.join(c['source']) for c in notebook['cells']]
        report['initial_commit_data_values_match']=True
        report['initial_commit_has_elapsed_day_log_ols']=any('np.polyfit(x, np.log(y), 1)' in c for c in cells)
    except (subprocess.CalledProcessError,FileNotFoundError):
        report['initial_commit_check']='Git history unavailable in this checkout'
    report['conclusion']='Old hard-coded economic-model constants are not the output of the documented notebook log regression. Their exact upstream derivation is not recorded; method/date/window comparisons do not establish it.'
    path=ROOT/'paper/validation/sequencing-method-audit.json'
    path.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(path)


if __name__=='__main__':
    main()
