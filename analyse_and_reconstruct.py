"""Audit transferred inputs; use native CERES outputs with shared ArchiCrop parameters."""
from pathlib import Path
import sys,io,json,random,datetime as dt
import numpy as np
import pandas as pd
import os
# 这里连接 DSSAT 和 ArchiCrop。先核对引擎采用的输入，再把群体指标转成单株逐日约束。
# 建议对照 DSSAT_native_daily.csv、daily_dynamics.json 和 constraints.csv 阅读。
B=Path(os.environ["DSSAT_RUN_DIR"]).resolve()
RUN=B/"run"
sys.path.insert(0,str(Path(__file__).resolve().parent))
from leaf_area_adapter import install
from openalea.archicrop.archicrop import ArchiCrop
from openalea.archicrop.display import build_scene
from openalea.plantgl.all import Tesselator

# 1. 跳过 DSSAT 文件头，从 @YEAR 读表。用年份和年内日序 DOY 恢复跨年的公历日期。
def read_output(name):
    text=(RUN/name).read_text(errors='replace')
    text=text[text.index('@YEAR'):]
    df=pd.read_csv(io.StringIO(text),sep=r'\s+')
    df['Date']=[(dt.date(int(y),1,1)+dt.timedelta(days=int(d)-1)).isoformat() for y,d in zip(df['@YEAR'],df.DOY)]
    assert df.Date.is_unique
    return df

# PlantGr2 提供叶面积和高度，PlantGrf 提供每日发育单位 DU。按日期配对，避免错行。
pg=read_output('PlantGr2.OUT');pf=read_output('PlantGrf.OUT');weather=read_output('Weather.OUT')
df=pg.merge(pf[['Date','DU']],on='Date',validate='one_to_one')
df.to_csv(B/'DSSAT_native_daily.csv',index=False)
# 在共有日期上比较转换前后的气象值。该检查只检验输入传递，不衡量模拟精度。
w=pd.read_csv(B/'weather_transferred.csv').merge(weather,on='Date',validate='one_to_one')
checks={f'{a}_max_error':float(abs(w[a]-w[b]).max()) for a,b in [('TMIN','TMND'),('TMAX','TMXD'),('SRAD_x','SRAD_y'),('RAIN','PRED'),('CO2','CO2D')]}
assert max(checks.values())<1e-8
# 以下总量是这套试验的已知值。若改用其他施肥或灌溉方案，需同步修改核对标准。
no=read_output('SoilNi.OUT');wat=read_output('SoilWat.OUT')
checks['N_fertilizer_kg_ha']=float(no.NAPC.max());checks['irrigation_mm']=float(wat.IRRC.max())
assert checks['N_fertilizer_kg_ha']==300
assert abs(checks['irrigation_mm']-109.2)<.51  # daily cumulative output rounded to integer mm
checks['soil_initial_water_warning']=(RUN/'WARNING.OUT').read_text(errors='replace').strip()
checks['weather_days_verified']=len(w)
# 将各层体积含水率乘层厚（cm），再乘 10 换成 mm，与引擎首日剖面储水量比较。
checks['raw_vs_actual_initial_water_mm']={'raw_converted':float(sum(pd.read_csv(B/'soil_transfer.csv').eval('SW_input * thickness_cm * 10'))),'actual_DSSAT':float(wat.SWTD.iloc[0])}

# 2. 只为已有叶面积且株高大于零的日期建模。动画仍保留此前的日历帧。
# density 为出苗后的株数/m²，与 .WHX 的 PPOE 一致，不能用播种粒数替代。
active=df[(df.LAIPD>0)&(df.CHTD>0)].copy().reset_index(drop=True)
density=262.8
# LAIPD 和 LAISD 分别表示累计形成和累计衰老的叶面积指数（m²/m²）。
# 除以密度得到 m²/株，再乘 10000 得到 cm²/株。保留两条曲线才能区分新叶展开和老叶衰退。
gross=active.LAIPD.to_numpy()*10000/density
sen=active.LAISD.to_numpy()*10000/density
assert np.min(np.diff(gross))>=0 and np.min(np.diff(sen))>=0
# 从首个有效日累加 DU，作为 ArchiCrop 判断器官发育阶段的时间输入。
# CERES 的 DU 受春化、光周期等影响。换用这套时间尺度后，出叶间隔和节间伸长期仍需校准。
tt=active.DU.cumsum().to_numpy()
# 本次 CERES-Wheat 版本的 CHTD 已经是 cm。它是整株高度，不需要再除以密度。
height=active.CHTD.to_numpy() # CERES module explicitly writes cm (generic DATA.CDE disagrees)
dyn={}
# 3. ArchiCrop 需要累计量和当天增量。首日以零为起点，后续用相邻有效记录做差。
# RSTD 的分段阈值是本试验对发育阶段的简化映射。字典序号从 1 开始，日期另存。
for i,r in enumerate(active.itertuples()):
    dyn[i+1]={'Date':r.Date,'Thermal time':float(tt[i]),'Thermal time increment':float(r.DU),
       'Phenology':'juvenile' if r.RSTD<1.2 else 'exponential' if r.RSTD<3 else 'repro',
       'Plant leaf area':float(gross[i]),'Leaf area increment':float(gross[i]-(gross[i-1] if i else 0)),
       'Plant senescent leaf area':float(sen[i]),'Senescent leaf area increment':float(sen[i]-(sen[i-1] if i else 0)),
       'Plant height':float(height[i]),'Height increment':float(height[i]-(height[i-1] if i else 0))}
# 绿色 LAI = 累计形成量 − 累计衰老量。对照直接输出的 LAID，检查分别舍入后可能出现的差值。
checks['DSSAT_LAI_output_rounding_max']=float(abs(active.LAIPD-active.LAISD-active.LAID).max())
# Fixed wheat architecture from the original experiment, supplied externally.
# 株型文件给出潜在叶节数、分蘖数、出叶间隔等。这里沿用示例参数，未重新筛选可行株型。
params=json.loads(Path(os.environ["WHEAT_ARCH_PARAMS"]).read_text(encoding="utf-8"))
# 只替换当前进程的叶片几何计算，详见 leaf_area_adapter.py。
install()
# 4. dynamic 为单株逐日约束，den 为出苗密度。每个日期保存一份 Blender 可以读取的网格。
def reconstruct(name,dynamic,den):
    out=B/name;out.mkdir(exist_ok=True);(out/'daily_meshes').mkdir(exist_ok=True)
    (out/'parameters.json').write_text(json.dumps(params,indent=2),encoding='utf-8')
    (out/'daily_dynamics.json').write_text(json.dumps(dynamic,indent=2),encoding='utf-8')
    # 固定两套随机数种子，使相同环境下的随机株型变化可复现。
    random.seed(42);np.random.seed(42)
    # 先建立潜在植株，再逐日生长。ArchiCrop 将新增叶面积和高度分配给仍可生长的器官。
    # 若主茎节间已结束伸长，当天的高度增量可能无法分配。本脚本没有把差额补到以后各天。
    plant=ArchiCrop(daily_dynamics=dynamic,**params);plant.generate_potential_plant();plants=plant.grow_plant()
    rows=[]
    for rec in dynamic.values():
        # 按日期取出器官拓扑图，生成保留衰老叶段的 PlantGL 场景。
        g=plants[rec['Date']];scene,_=build_scene(g,senescence=True)
        vertices=[];faces=[];materials=[];offset=0;mesh_area=0.;stem_top=0.
        for shape in scene:
            # 把每个器官曲面三角化。顶点由 cm 转成 m，三角形索引仍从该器官的第 0 个顶点开始。
            tess=Tesselator()
            if not shape.geometry.apply(tess):continue
            v=np.asarray(tess.triangulation.pointList,dtype=float).reshape(-1,3)/100
            f=np.asarray(tess.triangulation.indexList,dtype=int).reshape(-1,3)
            if not len(f):continue
            # 场景用 10000000 的偏移量标记衰老部分。还原器官编号后查询叶片或茎的类型。
            vid=int(shape.id)%10000000;dead=int(shape.id)>=10000000
            leaf=g.property('label').get(vid,'').startswith('Leaf')
            # 材质号必须与 render_dssat.py 的 mats 顺序一致，0 为绿叶，1 为茎，2 为衰老叶。
            mi=2 if dead else 0 if leaf else 1
            # 三角形两边叉积的模长除以 2 得到面积（m²）。仅累计绿色叶片的单面面积。
            if mi==0:
                q=v[f];mesh_area+=np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1).sum()/2
            # 只用非叶器官的最高点计算茎顶高度，换回 cm。叶尖高度不参与比较。
            if not leaf:stem_top=max(stem_top,float(v[:,2].max())*100)
            # 合并器官时给局部面索引加上此前的顶点总数，确保三角形仍引用原来的顶点。
            vertices.extend(v);faces.extend(f+offset);materials.extend([mi]*len(f));offset+=len(v)
        # 一个日期对应一个 NPZ，分别保存顶点坐标、三角形索引和逐面材质号。
        np.savez_compressed(out/'daily_meshes'/f"{rec['Date']}.npz",vertices=np.array(vertices,dtype=np.float32).reshape(-1,3),triangles=np.array(faces,dtype=np.int32).reshape(-1,3),materials=np.array(materials,dtype=np.int8))
        # 5. 分三个层次核对绿色 LAI。target 来自 DSSAT，organ 来自实际生长的器官，mesh 来自网格。
        # 器官面积的单位是 cm²，网格面积已是 m²，因此只有前者需要除以 10000。
        organ=sum(a-g.property('senescent_area').get(v,0) for v,a in g.property('visible_leaf_area').items())*den/10000
        rows.append(dict(Date=rec['Date'],target_LAI=(rec['Plant leaf area']-rec['Plant senescent leaf area'])*den/10000,
             organ_LAI=organ,mesh_LAI=mesh_area*den,target_height_cm=rec['Plant height'],mesh_stem_top_cm=stem_top))
    daily=pd.DataFrame(rows);daily.to_csv(out/'constraints.csv',index=False)
    # 这里只要求网格面积与器官面积相符。即使通过，器官仍可能未达到 DSSAT 的目标。
    # 排查株高偏差时，逐日比较 constraints.csv 的 target_height_cm 和 mesh_stem_top_cm。
    assert np.max(abs(daily.mesh_LAI-daily.organ_LAI))<1e-7
    return dict(days=len(daily),density=den,peak_target_LAI=float(daily.target_LAI.max()),peak_target_date=str(daily.loc[daily.target_LAI.idxmax(),'Date']),peak_mesh_LAI=float(daily.mesh_LAI.max()),
      max_mesh_target_LAI_error=float(abs(daily.mesh_LAI-daily.target_LAI).max()),LAI_MAE=float(abs(daily.mesh_LAI-daily.target_LAI).mean()),
      final_target_height_cm=float(daily.target_height_cm.iloc[-1]),final_mesh_stem_top_cm=float(daily.mesh_stem_top_cm.iloc[-1]),
      max_height_deficit_cm=float((daily.target_height_cm-daily.mesh_stem_top_cm).max()))
metrics=reconstruct("DSSAT_matched",dyn,density)
# 误差描述重建结果对模型目标的符合程度。判断田间预测精度还需要独立实测数据。
summary=dict(inputs=checks,results=metrics,calibrated=False,
    notes=["CERES development units are used as the architecture clock without recalibration.",
           "CERES PlantGr2 CHTD is written in cm in this build. Standard height is 100 cm.",
           "The geometry adapter conserves realized organ area, not unallocated growth.",
           "NEWTON is a proxy cultivar. No independent field validation."])
(B/"dssat_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
print(metrics)
print('AUDIT AND RECONSTRUCTION COMPLETE',flush=True)
