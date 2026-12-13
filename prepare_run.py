"""Transfer documented STICS wheat-example inputs to an isolated DSSAT run.

This is a known-input-matched exploratory run, NOT an identical Talent cultivar
experiment. No DSSAT coefficients are fitted to the STICS LAI output.
"""
from pathlib import Path
import xml.etree.ElementTree as ET
import datetime as dt
import json, shutil, hashlib, math, csv, subprocess
import pandas as pd

import os
# 1. 建立本次试验的独立目录。这里读取 STICS 示例的原始输入，只运行 DSSAT。
# B 下保存输入转换记录和日志，RUN 是 DSSAT 实际读写模型文件的工作目录。
B=Path(os.environ["DSSAT_RUN_DIR"]).resolve()
SRC=Path(os.environ["WHEAT_INPUT_DIR"]).resolve()
ENGINE=Path(os.environ["DSSAT_ENGINE_DIR"]).resolve()
RUN=B/"run"
RUN.mkdir(parents=True,exist_ok=False)
# 为整套输入记录 SHA-256，便于追溯版本。列入清单的文件不一定都参与数值计算。
files=["usms.xml","Ble_tec.xml","ble_ini.xml","climblej_sta.xml","climblej.1994","climblej.1995","sols.xml","plant/wheat_plt.xml"]
hashes={}
for f in files:
    src=SRC/f
    hashes[f]=hashlib.sha256(src.read_bytes()).hexdigest()
# 只复制引擎和参数库等运行文件，避免直接修改原安装目录。
for src in ENGINE.iterdir():
    if src.suffix.upper() in [".CDE",".SDA",".SPE",".ECO",".CUL",".CTR",".WDA"] or src.name.lower() in ['dscsm048.exe','dssatpro.v48']:
        shutil.copy2(src,RUN/src.name)

# 2. 从 XML 读取田间管理、分层土壤属性和模拟起始时的水氮状态。
# 仅收集可转为数值的 param 元素，跳过文本型参数。
def params(el):
    result={}
    for x in el.iter('param'):
        try: result[x.attrib['nom']]=float(x.text)
        except (TypeError,ValueError): pass
    return result
# 该示例从 1994 年 1 月 1 日起连续计日，1 表示第一天，超过 365 可跨到次年。
# DSSAT 的 YYDDD 由两位年份和三位年内日序组成，例如 94297 表示 1994-10-24。
def date(j): return dt.date(1994,1,1)+dt.timedelta(days=int(j)-1)
def yyd(j): return date(j).strftime('%y%j')
tec=ET.parse(SRC/'Ble_tec.xml').getroot(); p=params(tec)
soil=next(x for x in ET.parse(SRC/'sols.xml').getroot().iter('sol') if x.attrib['nom']=='solble')
sp=params(soil);initial=ET.parse(SRC/'ble_ini.xml').getroot().find('sol')
# 按相同层序把每层的厚度、容重与初始含水量、硝态氮、铵态氮配对。
layers=[{x.attrib['nom']:float(x.text) for x in t} for t in soil.findall('tableau')]
inits={tag:[float(x.text) for x in initial.find(tag)] for tag in ['Hinitf','NO3initf','NH4initf']}
# 本例按日期读取灌溉量（mm）和纯氮用量（kg N/ha）。积温触发的管理事件需另行解析。
events=[{x.attrib['nom']:float(x.text) for x in e} for e in tec.iter('intervention')]
irrig=[dict(date=str(date(e['julapI_or_sum_upvt'])),yyd=yyd(e['julapI_or_sum_upvt']),mm=e['amount']) for e in events if 'julapI_or_sum_upvt' in e]
fert=[dict(date=str(date(e['julapN_or_sum_upvt'])),yyd=yyd(e['julapN_or_sum_upvt']),N_kg_ha=e['absolute_value/%'],stics_type=e['engrais']) for e in events if 'julapN_or_sum_upvt' in e]

# 3. 写入逐日气象文件 .WTH。气温为 ℃，总辐射为 MJ/(m²·d)，降雨为 mm，CO₂ 为 ppm。
# PET_STICS 仅保留在核对表中，本次 DSSAT 根据自身配置计算潜在蒸散。
weather=[]
for year in [1994,1995]:
    for line in (SRC/f'climblej.{year}').read_text().splitlines():
        w=line.split();d=dt.date(int(w[1]),int(w[2]),int(w[3]))
        weather.append(dict(Date=str(d),YYDDD=d.strftime('%y%j'),TMIN=float(w[5]),TMAX=float(w[6]),SRAD=float(w[7]),PET_STICS=float(w[8]),RAIN=float(w[9]),CO2=float(w[12])))
wdf=pd.DataFrame(weather); assert len(wdf)==730 and wdf.Date.is_unique
# 用两年数据估算年均温 TAV 和最暖、最冷月均温之差 AMP。站点未知值以 -99 表示。
tmean=(wdf.TMAX+wdf.TMIN)/2
monthly=tmean.groupby(pd.to_datetime(wdf.Date).dt.month).mean()
tav=float(tmean.mean());amp=float(monthly.max()-monthly.min())
head=f'*WEATHER DATA : STICS official wheat example climblej 1994-1995\n@ INSI      LAT     LONG  ELEV   TAV   AMP REFHT WNDHT\n  STIC   48.000   -99.00   -99{tav:6.1f}{amp:6.1f}   2.5   2.5\n@DATE  SRAD  TMAX  TMIN  RAIN   CO2\n'
(RUN/'STIC9401.WTH').write_text(head+''.join(f"{r.YYDDD}{r.SRAD:6.1f}{r.TMAX:6.1f}{r.TMIN:6.1f}{r.RAIN:6.1f}{r.CO2:6.1f}\n" for r in wdf.itertuples()),encoding='ascii')
wdf.to_csv(B/'weather_transferred.csv',index=False)

# 4. 转换土壤剖面。厚度和层底深度均为 cm，bd 为干土容重（g/cm³）。
depth=0; sr=[]
for i,l in enumerate(layers):
    thick=l['epc'];depth+=thick;bd=l['DAF']
    # 质量含水率（%）乘容重再除以 100，得到体积含水率（cm³/cm³）。
    # LL 为水分下限，DUL 为排水上限。SAT 用孔隙度近似，假设土粒密度为 2.65 g/cm³。
    ll=l['HMINF']*bd/100;dul=l['HCCF']*bd/100;sat=1-bd/2.65
    assert 0<ll<dul<sat<1
    # sw 表示初始水分。引擎可能按下限调整，实际采用值需与 SoilWat.OUT 对照。
    sw=inits['Hinitf'][i]*bd/100
    # kg N/ha / (0.1 * BD g/cm3 * layer thickness cm) -> mg/kg
    no3=inits['NO3initf'][i]/(.1*bd*thick);nh4=inits['NH4initf'][i]/(.1*bd*thick)
    # 表层有机氮资料只覆盖 0–22 cm。跨界土层按厚度加权，深层有机碳等用试验假设值。
    mid=depth-thick/2
    # Surface total N extrapolated over top 22 cm only. Deeper C/N are priors.
    fraction=max(0,min(depth,22)-(depth-thick))/thick
    norg=sp['norg']*fraction
    oc=1.4*fraction + .10*(1-fraction)
    sr.append(dict(bottom_cm=depth,thickness_cm=thick,BD=bd,LL=ll,DUL=dul,SAT_estimated=sat,SW_input=sw,NO3_mgkg=no3,NH4_mgkg=nh4,OC_assumed_pct=oc,Norg_assumed_pct=norg,root_factor=math.exp(-.02*mid)))
# SOIL.SOL 描述土壤属性，初始水氮另写入 .WHX。保留固定列宽，避免字段错位。
soiltext='*SOILS: STICS solble transfer; estimated DSSAT-only fields documented in manifest\n\n*ST00000001  STICS       LO     120 solble transferred\n@SITE        COUNTRY          LAT     LONG SCS FAMILY\n climblej    Unknown       48.000   -99.00 -99\n@ SCOM  SALB  SLU1  SLDR  SLRO  SLNF  SLPF  SMHB  SMPX  SMKE\n   -99  0.15   6.0  0.50  60.0  1.00  1.00 IB001 IB001 IB001\n@  SLB  SLMH  SLLL  SDUL  SSAT  SRGF  SSKS  SBDM  SLOC  SLCL  SLSI  SLCF  SLNI  SLHW  SLHB  SCEC  SADC\n'
for r in sr:
    vals=[f"{r['bottom_cm']:6.0f}",'   -99',f"{r['LL']:6.3f}",f"{r['DUL']:6.3f}",f"{r['SAT_estimated']:6.3f}",f"{r['root_factor']:6.2f}",'  0.21',f"{r['BD']:6.2f}",f"{r['OC_assumed_pct']:6.2f}",'  23.1','   -99','   0.0',f"{r['Norg_assumed_pct']:6.3f}",'  7.00','   -99','   -99','   -99']
    soiltext+=''.join(vals)+'\n'
(RUN/'SOIL.SOL').write_text(soiltext,encoding='ascii');pd.DataFrame(sr).to_csv(B/'soil_transfer.csv',index=False)

# 5. 组装 DSSAT 小麦试验文件 .WHX。品种代码 IB0488 对应 NEWTON，作为 Talent 的替代。
# 试验起始日、播种日、密度和行距等固定在模板中，更换试验时也要同步核对 manifest。
text='''*EXP.DETAILS: STIC9401WH STICS WHEAT KNOWN-INPUT MATCH; NEWTON PROXY

*GENERAL
@PEOPLE
 Exploratory model transfer; not a calibrated Talent experiment
@NOTES
 Source: official ArchiCrop STICS v10 wheat example. All deviations in ../manifest.json.

*TREATMENTS                        -------------FACTOR LEVELS------------
@N R O C TNAME.................... CU FL SA IC MP MI MF MR MC MT ME MH SM
 1 1 0 0 STICS INPUT NEWTON PROXY   1  1  0  1  1  1  1  1  0  0  0  0  1

*CULTIVARS
@C CR INGENO CNAME
 1 WH IB0488 NEWTON_PROXY_NOT_TALENT

*FIELDS
@L ID_FIELD WSTA....  FLSA  FLOB  FLDT  FLDD  FLDS  FLST SLTX  SLDP  ID_SOIL    FLNAME
 1 STIC0001 STIC       -99     0 DR000     0     0 00000 -99    120  ST00000001 -99
@L ...........XCRD ...........YCRD .....ELEV .............AREA .SLEN .FLWR .SLAS FLHST FHDUR
 1             -99              48       -99               -99   -99   -99   -99   -99   -99

*INITIAL CONDITIONS
@C   PCR ICDAT  ICRT  ICND  ICRN  ICRE  ICWD ICRES ICREN ICREP ICRIP ICRID ICNAME
 1    WH 94290     0     0     0     0   -99     0     0     0     0     0 STICS_INITIAL
@C  ICBL  SH2O  SNH4  SNO3
'''
# 初始条件逐层写入层底深度、体积含水率、铵态氮、硝态氮。注意两种氮的列顺序。
for r in sr: text+=f" 1{r['bottom_cm']:6.0f}{r['SW_input']:6.3f}{r['NH4_mgkg']:6.2f}{r['NO3_mgkg']:6.2f}\n"
# 播种密度为 311 粒/m²，出苗密度为 262.8 株/m²。后者也用于把 LAI 换算成单株面积。
# 本例行距取 16 cm，播深为 2.5 cm。
text+='''
*PLANTING DETAILS
@P PDATE EDATE  PPOP  PPOE  PLME  PLDS  PLRS  PLRD  PLDP  PLWT  PAGE  PENV  PLPH  SPRL                        PLNAME
 1 94297   -99   311 262.8     S     R    16     0   2.5   -99   -99   -99   -99     0                        -99

*IRRIGATION AND WATER MANAGEMENT
@I  EFIR  IDEP  ITHR  IEPT  IOFF  IAME  IAMT IRNAME
 1   1.0   -99   -99   -99   -99   -99   -99 STICS_RECORDED
@I IDATE  IROP IRVAL
'''
# 按事件逐条写入日期和用量。FE001 是本次试跑对原肥料类型的近似映射。
for e in irrig:text+=f" 1 {e['yyd']} IR001 {e['mm']:5.1f}\n"
text+='\n*FERTILIZERS (INORGANIC)\n@F FDATE  FMCD  FACD  FDEP  FAMN  FAMP  FAMK  FAMC  FAMO  FOCD FERNAME\n'
for e in fert:text+=f" 1 {e['yyd']} FE001 AP001     0 {e['N_kg_ha']:5.0f}     0     0     0     0   -99 STICS_N\n"
text+='''
*RESIDUES AND OTHER ORGANIC MATERIALS
@R RDATE  RCOD  RAMT  RESN  RESP  RESK  RINP  RDEP  RMET
 1 94297 RE201  2000  0.70     0     0   100    22 AP003

*SIMULATION CONTROLS
@N GENERAL     NYERS NREPS START SDATE RSEED SNAME.................... SMODEL
 1 GE              1     1     S 94290  2150 STICS_INPUT_NEWTON_PROXY
@N OPTIONS     WATER NITRO SYMBI PHOSP POTAS DISES  CHEM  TILL   CO2
 1 OP              Y     Y     N     N     N     N     N     N     W
@N METHODS     WTHER INCON LIGHT EVAPO INFIL PHOTO HYDRO NSWIT MESOM MESEV MESOL
 1 ME              M     M     E     R     S     C     R     1     G     R     2
@N MANAGEMENT  PLANT IRRIG FERTI RESID HARVS
 1 MA              R     R     R     R     M
@N OUTPUTS     FNAME OVVEW SUMRY FROPT GROUT CAOUT WAOUT NIOUT MIOUT DIOUT VBOSE CHOUT OPOUT FMOPT
 1 OU              N     Y     Y     1     Y     N     Y     Y     N     N     Y     N     N     A

@  AUTOMATIC MANAGEMENT
@N PLANTING    PFRST PLAST PH2OL PH2OU PH2OD PSTMX PSTMN
 1 PL          94297 94297    40   100    30    40    10
@N IRRIGATION  IMDEP ITHRL ITHRU IROFF IMETH IRAMT IREFF
 1 IR             30    50   100 GS000 IR001    10     1
@N NITROGEN    NMDEP NMTHR NAMNT NCODE NAOFF
 1 NI             30    50    25 FE001 GS000
@N RESIDUES    RIPCN RTIME RIDEP
 1 RE            100     1    22
@N HARVEST     HFRST HLAST HPCNP HPCNR
 1 HA              0 95335   100     0
'''
(RUN/'STIC9401.WHX').write_text(text,encoding='ascii')
# 保留数据来源、固定值和未校准假设，便于解释试跑与原示例的差异。
manifest=dict(status='exploratory_known_input_match_NOT_exact',source='official repository wheat tutorial; not the paper sorghum light experiment',hashes=hashes,
    sowing_date=str(date(297)),simulation_start=str(date(290)),seed_density_m2=311,established_population_m2=262.8,
    established_population_source='Rounded STICS simulated established density 262.79498; a shared-state assumption, not independent field measurement',
    sowing_depth_cm=2.5,irrigation=irrig,fertilizer=fert,total_irrigation_mm=sum(x['mm'] for x in irrig),total_N_kg_ha=sum(x['N_kg_ha'] for x in fert),
    stics_cultivar='Talent',dssat_cultivar='NEWTON IB0488, unchanged from previous run; NOT Talent',
    deviations=[
    'Talent CERES coefficients unavailable; no automatic mapping and no fitting to STICS LAI.',
    'DSSAT initialization raises subsoil water below LL to LL and surface below 0.3LL to 0.3LL; raw converted values preserved in soil_transfer.csv.',
    'SAT estimated as 1-BD/2.65; bulk density, field capacity and wilting point transferred directly with units converted.',
    'DSSAT soil drainage fraction 0.5, runoff curve number 60, root factor exp(-0.02*middepth), Ksat 0.21 cm/h are uncalibrated transfer assumptions; STICS infil is not identical to Ksat.',
    'Topsoil C:N assumed 10 to convert 0.14% organic N over 22 cm; deeper organic carbon assumed 0.10%; silt and CEC missing.',
    'Row spacing 0.16 m assumed because STICS radiative-transfer row structure is disabled and interrang=0 is not a usable row spacing.',
    'Fertilizer engrais=1 mapped to ammonium nitrate FE001 as a trial assumption; dates and N amounts exact.',
    '2 t/ha residue with 0.7% N transferred as generic cereal residue, 100% incorporated to 22 cm; exact STICS auto incorporation and tillage effects not reproduced.',
    'STICS supplied PET not consumed by DSSAT Priestley-Taylor evaporation option; shared weather does not mean identical ET process.',
    'Rain N deposition, STICS-specific nitrogen transformations and crop temperature processes not replicated.',
    'Unknown longitude/elevation retained as -99; latitude 48 degrees and daily CO2 330 ppm from source. TAV and AMP estimated from two-year mean temperatures/monthly range, not a long-term climatology.',
    'This program runs DSSAT only. It uses local input files and does not run STICS.'
    ], field_validated=False)
(B/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:manifest[k] for k in ['status','sowing_date','total_irrigation_mm','total_N_kg_ha','stics_cultivar','dssat_cultivar']},ensure_ascii=False),flush=True)
# 6. 在 RUN 中以 C 模式运行 .WHX 的第 1 个处理。标准输出和错误输出合并保存，
# 便于失败时从 dssat_run.log 排查。PlantGr2.OUT 是后续重建的主要输入。
result=subprocess.run([str(RUN/'dscsm048.exe'),'C','STIC9401.WHX','1'],cwd=RUN,capture_output=True,timeout=90)
(B/'dssat_run.log').write_bytes(result.stdout+result.stderr)
result.check_returncode()
assert (RUN/'PlantGr2.OUT').is_file(), 'Missing CERES-Wheat output'
print('exit',result.returncode);print((result.stdout+result.stderr).decode(errors='replace')[-4500:])
