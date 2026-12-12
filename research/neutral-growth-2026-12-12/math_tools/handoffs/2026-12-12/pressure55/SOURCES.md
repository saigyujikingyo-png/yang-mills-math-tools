# 原作用核对与复算记录

## 版本和量词

原件采用 Yang–Mills 组公开仓固定提交 [3456e5e75cf8d4cd558955a5c7638fba2d68f464](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。2026-12-12 对下列六份本地原档逐件按该提交的 [SOURCES.sha256](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/SOURCES.sha256) 校验，六件均通过。这里采用原件规定的 Wilson 家族为前提，没有重新编译整套 Lean 证明。

- [MatrixGroup.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L104-L141) 固定酉表示维数及归一实迹。本文 \(d\) 是群非平凡不可约维数下界，通常不能直接用原表示维数代替。
- [Law.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 给出面和、积 Haar、裸权与归一。[PublicWilson.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L19-L90) 明确四维几何、原耦合以及每个适用体积先取全细化极限。检验式是每格每点 6 个面，故双热圆求导系数为 \(12nX_1X_2X_3\)。
- [Scale.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L100) 给格距和周期。辅助矩形仅在同一裸耦合下比较普通配分，不假定其局域极限。[Continuum.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L25-L43) 先固定家族再细化抽取顺序。
- [RawAxis.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L44) 的 zeroUp_bound 包括 \(m=N\)。正斜率和发散尺度意味着任一固定强耦合区间最终都会被离开。要应用[热熵条件](../thermal-entropy/ENTROPY.md)，仍需在原同一物理空间上控制到真实 \(\beta(N,p)\) 的有符号积分。

## 外部结果与使用边界

- [M. Lüscher，DESY-76-054，1977](https://bib-pubdb1.desy.de/record/396349?ln=en) 给 Wilson 规范不变态的正转移背景。[本文第 2 节](README.md) 直接由非负特征标系数和规范投影建立所需的半正性及常块下界，仅凭正性还没有一致谱隙。最小核查是把规范平均逐层积回普通配分，检查单步乘法常数在热迹比中消失。
- [NIST DLMF 10.25.2](https://dlmf.nist.gov/10.25.E2)、[10.29.1–2](https://dlmf.nist.gov/10.29)、[10.32.2](https://dlmf.nist.gov/10.32.E2) 给 \(I_\nu\) 正项级数、递推及积分。这里仅用正实半轴与整数阶。核查 \(2tC'(t^2)/C(t^2)=I_2(t)/I_1(t)\)，及 \(d_1(t)=t/4+O(t^3)\)，可排除规范化角度差一倍的错误。
- [Y. Sakai 与 K. Iwata，arXiv:1605.00019v2](https://arxiv.org/abs/1605.00019v2) 提供有限概率向量不同阶 Rényi 极值背景。这里仅用高矩分支，已在[本文第 4 节](README.md) 对可数向量直接证明，最小检验为二态取等和 \(1<t<s\) 反向。
- [H. Shen、R. Zhu、X. Zhu，arXiv:2204.12737，(1.1)–(1.2)](https://arxiv.org/pdf/2204.12737#page=4) 对强耦合格点模型给出指数衰减等结果。其基本 \(SU(N)\) 作用系数为 \(N\beta_{\rm paper}\operatorname{ReTr}\)，故与本文的换算为 \(\beta=N^2\beta_{\rm paper}\)。有限格 Langevin 演化和物理时间转移的谱隙需区分，也不能只靠固定耦合的相关衰减估计增长盒的总热熵。
- [A. Mihajlovic，arXiv:2611.11534，内页标记 V5，定理 18.1](https://arxiv.org/pdf/2611.11534#page=130) 的 .354 是三条边条件泛函的证书，转为物理隙还需要文中假设 17.1 和 17.2。最小核查为读表 5 最后两列所附条件。此处不引入这两个假设，也没有直接比较不同对象的最优范围。
- [M. Caselle、A. Nada、M. Panero，arXiv:1505.01106v3，(2.14)](https://arxiv.org/pdf/1505.01106v3#page=6) 展示有限温度面期望与零温参考之间的压力积分。本文使用同一有限空间中 \(n,2n\) 两个时间周期，直接求导并在有限下端保留严格余项。测量结果和胶球气体拟合不作为证明输入。

## 独立复算与否证点

从项目根运行，使用 Python 3.10 或更新版本的标准库。无需联网、第三方依赖和外部数据，不写文件。

    python3 -B math_tools/handoffs/2026-12-12/pressure55/check.py

1. 几何枚举检查 \(4^3\) 片上 192 条边和 192 个面，每条边每个方向有四条共面伙伴，平行对边彼此不共面，且各缝与基本方面的模二交数为零。
2. 对十二档通用 \(d\) 和基本 \(SU(2)\) 的两个八符号积分用有理数上、下界复算。关键输出约为 \(R=.9904689836,\ R_u=1.40201861982,\ I_*=.14143003625\)，均为上界的打印近似。末次断言在打印前后的有理数上直接检验纯度大于 .94924896。
3. [四边链反例](SU2.md) 使用相同原指数边核，负缝使归一辅助配分严格小于 .998。把每份 \(Z_\nu-1\) 当作非负会使离散 Fourier 平方估计缺失一侧。它不否定原四维热熵非负。
4. 有限扩盒只用浮点提议，180 条轴比较清分母后逐条作整数断言。到 \(L=64\) 时赔率参数为 \(393233489/500000000\)。无穷尾的不等式见[本文第 4 节](README.md)，脚本验证其有理常数。脚本没有检验弱耦合端，亦没有替代解析证明。
