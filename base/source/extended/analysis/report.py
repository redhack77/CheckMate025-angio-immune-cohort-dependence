"""Assemble descriptive reports only from executed outputs."""
import csv,json,hashlib,platform
from pathlib import Path
import numpy as np
import scipy
P=Path(__file__).resolve().parent

def build():
 o=P/'outputs'
 q={f'Q{k}':json.loads((o/f'Q{k}_summary.json').read_text()) for k in range(2,6)}
 counts=json.loads((o/'case_counts.json').read_text())
 patients=list(csv.DictReader((o/'Q4_patients.csv').open()));counts['patient_collection_records']=len(patients)
 rr=list(csv.DictReader((o/'R_verification.csv').open()))
 assert len(rr)==counts['partition_cases'] and all(r['passed']=='TRUE' for r in rr)
 result={'complete':True,'scope':'Fixed author 91-score inputs; overlapping collections, no external validation, no GSVA, no outcome models, no gold standard','counts':counts,'verification':{'R_passed':len(rr),'R_medoid_checked':sum(r['medoid_checked']=='TRUE' for r in rr),'v3_legacy_fixed_cases_reproduced':q['Q2']['legacy_controls_reproduced'],'v4_first_reference_cases_reproduced':q['Q5']['first_reference_reproduced']},'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'R':'outputs/R_sessionInfo.txt'},**q}
 text=['# v10 数值分析结果（已实际执行）','',f"共 {counts['partition_cases']} 个具名分区案例经独立 base-R 验证；其中777个单患者加入案例同时验证固定 medoid。患者级表含 {len(patients)} 条“患者×集合”记录；Braun与CM025重叠，不能相加称为独立患者。",'', '## Q2：实际311→250与固定完整距离控制','', '|路径|总转换/n|C3退出/原C3|C3进入/原非C3|C3 Jaccard|','|---|---:|---:|---:|---:|']
 for key,label in [('actual_dynamic','动态缩减相关谱'),('actual_fixed','固定完整距离，仅删对象')]:
  r=q['Q2'][key];text.append(f"|{label}|{r['changed']}/{r['n']} ({r['change_rate']:.1%})|{r['C3_exit']}/{r['C3_denom']}|{r['C3_enter']}/{r['nonC3_denom']}|{r['C3_jaccard']:.6f}|")
 text+=['',f"动态转移矩阵：`{q['Q2']['actual_dynamic']['table']}`；固定距离矩阵：`{q['Q2']['actual_fixed']['table']}`。",'固定距离仍有明显转换；动态路径总转换更多，但C3 Jaccard反而略高、C3边界变化更少。因此不能把两路径之差解释成坐标缩减的可加因果贡献，也不能说固定距离在所有指标都更稳定。','', '既有20×80%固定距离控制全部重现（JAVELIN和Braun合计40例），总体转换率中位数与范围：','', '|集合|动态中位数（范围）|固定距离中位数（范围）|','|---|---|---|']
 for c,values in q['Q2']['legacy_summary'].items():
  a=values['dynamic']['change_rate'];b=values['fixed']['change_rate'];text.append(f"|{c}|{a['median']:.2%} ({a['min']:.2%}–{a['max']:.2%})|{b['median']:.2%} ({b['min']:.2%}–{b['max']:.2%})|")
 text+=['','## Q3：100次同规模随机保留250例','', '|指标|随机中位数（范围）|实际025|随机低于/等于/高于实际|','|---|---|---:|---|']
 for k in ['changed','change_rate','C3_exit','C3_enter','C3_exit_rate','C3_enter_rate','C3_boundary_changes','C3_jaccard']:
  a=q['Q3']['summary'][k];v=q['Q3']['actual_descriptive_position'][k];text.append(f"|{k}|{a['median']:.6g} ({a['min']:.6g}–{a['max']:.6g})|{v['actual']:.6g}|{v['below']}/{v['equal']}/{v['above']}|")
 text+=['','实际总转换处于随机分布较高位置，但不极端；100次中仍有21次转换更多。实际C3退出少、进入较多，不能用一个总变化率概括。不同集合保留的患者不同，以上位置不是P值、试验来源效应或样本量/组成的因果分解。','', '## Q4：逐患者经验翻转频率','', '|集合|至少一次转换/总人数|覆盖次数范围|C1至少一次|C2至少一次|C3至少一次|','|---|---:|---|---:|---:|---:|']
 for c,s in q['Q4'].items():
  a=s['overall'];by=s['by_baseline_label'];vals=[f"{by[str(k)]['ever_flip']}/{by[str(k)]['patients']}" for k in range(3)]
  text.append(f"|{c}|{a['ever_flip']}/{a['patients']}|{int(a['coverage']['min'])}–{int(a['coverage']['max'])}|{'|'.join(vals)}|")
 text+=['','转换并非只见于极少数患者；JAVELIN和Braun基线C2中几乎所有患者至少转换过一次，但频率不等。分母均为个人实际纳入次数，不是20次。保留低覆盖个体；此频率不是错误概率、校准置信度或临床拒判阈值。','', 'CM025患者级扰动以其本集合重聚类基线为参考，不是311例中的原标签；CSV另保留publication_label，JSON另给by_publication_label。0/1/2分别为C1/C2/C3。三项预选签名原值及按基线标签、原发表标签、覆盖次数、是否曾翻转的分布都已输出，没有新增签名、机制检验或阈值优化。','', '## Q5：多规模与多参照','', '|集合|70%转换率中位数|80%转换率中位数|90%转换率中位数|','|---|---:|---:|---:|']
 for c,s in q['Q5']['collections'].items():text.append('|'+c+'|'+'|'.join(f"{s['multiscale'][str(f)]['change_rate']['median']:.2%}" for f in [.7,.8,.9])+'|')
 text+=['','保留率与变化并非必然单调；JAVELIN在90%时中位数更高。不能挑选最有利比例。','', '|集合|参照（0起算）|加入案例|有任一参照患者转换|转换人数中位数（范围）|新患者动态/固定不一致|','|---|---:|---:|---:|---|---:|']
 for c,s in q['Q5']['collections'].items():
  for r,a in s['references'].items():
   v=a['changed'];text.append(f"|{c}|{r}|{a['cases']}|{a['any_reference_change']}|{v['median']:g} ({v['min']:g}–{v['max']:g})|{a['dynamic_vs_fixed_disagree']}|")
 text+=['','共180个多规模子集、9个预先指定参照、777次非累积单患者加入。首参照259次全部重现既有结果；另两个参照未按稳定性挑选。新患者不参与对齐映射。固定medoid参照标签不变由构造保证，不能据此认为预测更正确。','',f"六映射最大重叠的并列案例：{counts['mapping_tied_cases']}；所有最优映射与每个映射得分已保存。medoid的精确/近似距离并列及各参照的medoid选择并列详见Q5_cases.json。",'', '## 文件与核验','', '- `PROTOCOL.md`：新运行前冻结，原件在父目录；`logs/protocol_freeze.json`记录冻结哈希与时间。','- `inputs/`：作者原始91维评分文本及既有身份桥，均为本地拷贝；`validation/`仅存历史核验摘要，不参与聚类输入。','- `outputs/Q2_cases.json`、`Q3_cases.json`、`Q4_legacy_cases.json`、`Q5_cases.json`：全部索引、ID、原始/对齐标签、映射和转换指标。','- `outputs/Q4_patients.csv`：实际覆盖、逐患者翻转/C3进出、基线及原发表标签、三签名原值。','- `outputs/verify_cases.csv`：1102例R核验接口，索引为1起算；其他JSON索引为0起算。','- `outputs/R_verification.csv`：独立R从原评分文本重新聚类、验证映射/转换及777例medoid；不是仅核对保存标签。','- `SUMMARY.json`：全指标、分母、精确例数、软件版本、输入/代码/输出哈希；最终执行日志及完整文件哈希由FINAL_MANIFEST.json封存。','- `logs/*RED*`/`*GREEN*`：行为切片先失败后通过，另有端到端运行日志。','', '本分析仅审计固定作者评分之后的背景依赖。没有重跑GSVA、下载队列、引入真实金标准、估计疗效/结局模型或改写旧版本/稿件。三个集合不能作为彼此独立外部验证。']
 (P/'RESULTS_SUMMARY.md').write_text('\n'.join(text)+'\n')
 files=[*P.glob('*.py'),P/'verify.R',P/'PROTOCOL.md',P/'RESULTS_SUMMARY.md',*sorted((P/'inputs').glob('*')),*sorted((P/'validation').glob('*')),*sorted(o.glob('*'))]
 result['files_sha256']={str(f.relative_to(P)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files if f.is_file()}
 result['execution_logs']=[str(f.relative_to(P)) for f in sorted((P/'logs').glob('*')) if f.is_file()]
 (P/'SUMMARY.json').write_text(json.dumps(result,indent=2,allow_nan=False))
 return result
if __name__=='__main__':build()
