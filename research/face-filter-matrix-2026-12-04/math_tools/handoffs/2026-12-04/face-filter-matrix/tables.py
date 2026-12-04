"""Render outward-rounded entries of the full two-source tables from the public reports."""
from math import floor,ceil
import json
from observables import HERE

def interval(lo,hi,scale=1,digits=4):
    ten=10**digits
    lo=floor(lo*scale*ten)/ten
    hi=ceil(hi*scale*ten)/ten
    return f"[{lo:.{digits}f}, {hi:.{digits}f}]"

def table(matrices,sources,scale,digits):
    out=["| 盒边与行 | 第一读者 | 第二读者 |","|---|---:|---:|"]
    for l,mat in matrices:
        for i,label in enumerate(sources):
            row=[interval(mat["lo"][i][j],mat["hi"][i][j],scale,digits) for j in range(2)]
            out.append(f"| {l}，{label} | {row[0]} | {row[1]} |")
    return "\n".join(out)

def render():
    doc=json.loads((HERE/"report.json").read_text())
    parts=["# 同源残差与单布局成本的完整工作区间",
           "同一盒所有表元在 82 个坐标的同一工作事件中。每盒另计原纯度后为 .045，真实双时间端片满足 ℓ≥96。区间两端向外取整。矩阵 R 的行按 PM、f⋆ 排列，成本 K 的行列顺序均与读者相同。"]
    for key,name,sc,cs in (("two_readers","基本面差和基本面平方差",1e3,1),("fitted","按冻结系数组合的两个读者",1e6,1e6)):
        p=[(l,doc[l][key]["population_bounds"]) for l in ("4","6")]
        parts.extend(["## "+name,
                      "扣旧后的有符号净响应 R，表内数值应乘 "+("10⁻³" if sc==1e3 else "10⁻⁶")+"。",
                      table([(l,v["signed_residual"]) for l,v in p],("PM","f⋆"),sc,4),
                      "扣旧后的单布局成本 K，"+("原单位。" if cs==1 else "表内数值应乘 10⁻⁶。"),
                      table([(l,v["innovation_cost"]) for l,v in p],("第一读者","第二读者"),cs,6 if cs==1 else 5)])
    cal=json.loads((HERE/"calibration.json").read_text())
    parts.extend(["## 用独立同盒分母收紧弱行",
                  "第一列另用原 24 组时间矩与基本面平移恒等式。完整两格层布局及单切口成本沿用上表。以下净配对单位均为 10⁻⁶。",
                  "| 盒边 | 基本面差 | 基本面平方差 | 含同盒原分母的工作风险上端 |\n|---|---:|---:|---:|\n"+
                  "\n".join("| "+l+" | "+" | ".join(interval(*v,1e6,3) for v in cal[l]["weak_row_recalibrated"])+
                             " | "+format(ceil(cal[l]["weak_row_risk"]*1e6)/1e6,".6f")+" |" for l in ("4","6")),
                  "两盒的净成本本征值下端分别为 .0016211、.0045916。真实原读者在扣旧后保有两个方向；弱源在这些方向上的配对仍含零。六格冻结拟合表内 PM 对第二读者的净配对上端小于 −0.7134×10⁻⁶，保留该交叉的负号。",
                  "原源 Gram、全部旧预测包围、零动量误差、每个平移距离的有符号交乘和单布局裸成本均在报告中。预测份额使用单个实际布局的完整成本归一。[全精度报告](report.json) · [同盒校准](calibration.json)"])
    return "\n\n".join(parts)+"\n"
if __name__=="__main__":print(render(),end="")
