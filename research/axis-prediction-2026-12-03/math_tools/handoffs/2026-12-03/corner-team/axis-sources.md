# 中性热迹换轴、短圆分母与同一指定相

2026-12-03，资料线独立复核。目标是原四维周期基本表示 \(SU(2)\) Wilson 格所选的同一相，在该相的稠密局域词上排除统一的正能窗。下文把有限格恒等式、条件传递和数值工作事件分开。

**结论。** 固定时间轴的中性投影换轴后含四个磁背景，每个权为 \(1/4\)。若只用六位中心扭转的常系数线性组合，要求四轴置换不变、每个电磁块的谱重数是非负整数、原磁零块仅保留重数一的中性扇区，则仅有两种解。带 Pfaffian 符号的方案所加热迹较小，仍须付短圆分母。另有一个独立的平移上界，可复用周期轴移和三向电扭转的分开测量。两者均不能仅凭现有有限盒读数推出所选相的质量隙。

## 1. 换轴时实际出现的四个磁背景

以 \(b_{ij}\in\mathbb F_2\) 表示在 \(ij\) 面的一张闭对偶片上翻转 Wilson 半迹的符号，\(Z_b>0\) 为真实配分。以轴 0 作时间，令 \(k_i=b_{0i}\)，\(m_i=b_{jk}\)，这里 \(i,j,k\) 两两不同且属空间轴。沿时缝插入中心翻转 \(R_k\)，保留空间磁扭转的单步转移为 \(T_m=M_mDM_m\ge0\)。记
\[
 Z_{m,k}^{\rm tw}(t)=\operatorname{Tr}R_kT_m^t,\quad
 A_{m,e}(t)=\operatorname{Tr}\Pi_eT_m^t,\quad
 \Pi_e=2^{-3}\sum_k(-1)^{e\cdot k}R_k,\quad
 Z_Q=A_{0,0},\quad Z=Z_{0,0}^{\rm tw}.
\]
正扭转积分给 \(0\le A_{m,e}\le A_{m,0}\)。取任一方向为时间，去掉含该方向的所有扭转只会增大配分，因为正迹中插入的是酉算子。逐轴进行即 \(Z_b\le Z\)。固定横截面令时间趋于无穷，取根得所有块的谱半径至多为原周期真空 \(\lambda_0\)。真空唯一且中性。

固定 \(Z_Q^{(0)}=2^{-3}\sum_{b_{01},b_{02},b_{03}}Z_b\)，其余位为零。改以轴 1 为时间，按新空间坐标 \(0,2,3\) 排列，有
\[
 k'=(b_{01},0,0),\qquad m'=(0,b_{03},b_{02}),\qquad
 Z_Q^{(0)}(L)=\tfrac14\sum_{u,v=0}^1
          \operatorname{Tr}_{e'_0=0}T_{(0,u,v)}^L.                 \tag{1}
\]
新电分量 \(e'_2,e'_3\) 都自由。若把这里所有本征值的 \(L\) 次幂归一成概率 \(z_j\)，则沿 1 轴伸长为 \(bL\) 后的比值为
\[
 \frac{Z_Q^{(0)}(bL)}{Z_Q^{(0)}(L)^b}=4^{b-1}\sum_jz_j^b.
\]
在纯度分母里该因子还要平方。它无法直接享用正整数重数的上界 1。原树[换轴反例式 (6)–(8)](../../../../scalar/mixed_paired_flux_gluing.md)用固定横截面 \(H^3,\ H\ge2\)，小正 \(\beta\)，得到
\(\log\lambda_0(T_0)-\log\lambda_0(T_m)=2|m|H(\beta/4)^{H^2}+O_H(\beta^{H^2+1})\)。首项来自 \(H^2\) 张面组成的平直绕行二环面。固定小正耦合再令 \(L\to\infty\)，上式的加倍比趋于 **4**。这是真实有限横截面反例，其顺序不等同于连续极限。

## 2. 两种可换轴补全及其唯一性

令 \(W=\tfrac18\sum_b w(b)Z_b\)。在每个时间切法写
\[
 c(m,e)=\tfrac18\sum_k w(m,k)(-1)^{e\cdot k},\qquad
 w(m,k)=\sum_e c(m,e)(-1)^{e\cdot k}.
\]
若 \(w\) 在四轴置换下不变，\(c(m,e)\in\mathbb Z_{\ge0}\)，且 \(c(0,e)=\mathbf1_{e=0}\)，则存在一个 \(\sigma=\pm1\) 使
\[
 w(b)=\sigma^{\,b_{01}b_{23}+b_{02}b_{13}+b_{03}b_{12}},\qquad
 W_+=\sum_m A_{m,0},\qquad W_-=\sum_m A_{m,m}.                    \tag{2}
\]

**证明。** 把六位当作四顶点简单图的六条边。磁零条件使每张星图及其子图权重为 1。若磁边数为 1 或 2，仅有磁边时仍是一张星的子图，故 \(\sum_e c(m,e)=w(m,0)=1\)，每个这种切片只能是单个字符。

* 一条磁边时，与其相邻的两条单独时边都给权 1，互补的那条给同一个符号 \(\sigma\)。两条相邻时边同时出现即三角形，权仍为 1。因此三条磁边的切片也只能是单个字符。
* 两条磁边时，连向公共顶点的时边给星图，权 1。另两条各给一条长为 3 的路径。改以路径的度 2 顶点作时间，余下一条磁边，两个时边中恰有一个与其互补，故权 \(\sigma\)。
* 三条磁边时，任一时边给三角形加一条尾边。改以三角形中度 2 的顶点作时间，落入上一种切法，两个时边分别连向公共顶点和非公共顶点，故权 \(\sigma\)。

三个生成元上的值决定字符，遂得 (2)。这也证明每个磁块都必须出现一次。独立枚举 64 张有标号图在 24 个置换下的 11 种图类，固定 4 种星子图，在上述字符论证已给出的正负号范围内检查其余 \(2^7\) 组赋值，恰有这两组的所有 Fourier 分子均属 \(\{0,8\}\)。因 \(A_{m,m}\le A_{m,0}\)，在这两个选择之间，\(W_-\) 的附加热迹最小。这个比较逐时间成立，不能据此给两个归一纯度排序。分类限于上述线性、置换及重数条件，未排除带额外自由度的构造、依赖几何的权或专门针对 Wilson 谱的分数重数不等式。

在 (2) 的任一方案，原树[相邻整数扩盒式 (1)–(2)](../../../../scalar/mixed_paired_fractional_scale.md)的轴互换和实幂估计均成立。具体地，时间 \(n\)、一根空间轴 \(2n\) 伸长为 \(2bn\)，固定其余轴、\(a,\beta\)。令 \(A,B\) 分别是取该空间轴作时间时，旧时间方向宽 \(n,2n\) 的直和转移，\(z_i\propto\lambda_i(A)^{2n},\,w_i\propto\lambda_i(B)^n\)。轴对称给 \(\operatorname{Tr}B^n=\operatorname{Tr}A^{2n}\)，故
\[
 p=\sum_i w_i^2,\qquad p_{\rm new}=\frac{\sum_i w_i^{2b}}{(\sum_i z_i^b)^2}
 \ge \sum_iw_i^{2b}.
\]
此时 \(\sum_i z_i^b\le1\)。几何长度 \(2bn\) 仍取整数，实幂只处理谱。逐格伸长能消除二进链遗漏某些体积的问题，不能把不同 \(\beta\) 的链直接接在一起。

## 3. 短圆分母的必要条件

置 \(p_Q=Z_Q(2n)/Z_Q(n)^2\)，\(p_W=W(2n)/W(n)^2\)，\(r(t)=W(t)/Z_Q(t)-1\)。严格有
\[
 p_W=p_Q\,\frac{1+r(2n)}{(1+r(n))^2},\qquad
 p_W\ge \frac{p_Q}{(1+r(n))^2}.                                  \tag{3}
\]
立方空间的非零磁类重数分别为 \(3,3,1\)。三向纯电实验只测了 \(m=0\)，得不到这些附加热迹。六位正律中若 \(F_t=\Pr(b=0)\)，\(\eta_t=\mathbb E(-1)^{\mathrm{Pf}(b)}\)，则 \(p_{W_-}=8p_{\rm per}\eta_{2n}F_n^2/(\eta_n^2 F_{2n})\)。这里的 \(F_t\) 和下文三位实验中的 \(f_t\) 不能混用。

**先筛除不可能的种子。** 若 \(p_W\ge p_*>1/2\)，概率列的最大项至少为 \(a_*(p_*)=(1+\sqrt{2p_*-1})/2\)。原真空也在直和的最高处，故
\[
 \frac{\lambda_0^n/Z_Q(n)}{1+r(n)}\ge a_*(p_*),\qquad
 r(n)\le\frac{\sqrt{p_Q}}{a_*(p_*)}-1,\qquad p_Q\ge p_W.           \tag{4}
\]
最后一项可直接看出。把直和的归一概率列按原中性块 \(q=Z_Q(n)/W(n)\) 与其余块拆开。最高概率在原块，\(q\ge p_W>1/2\)，故 \(q^2p_Q\ge p_W-(1-q)^2\ge q p_W\)。例如二进门槛 \(0.977038483\) 要求 \(r(n)\le0.011753\)，即使假定 \(p_Q=1\) 也如此。逐格起点 \(n=3\) 的充分门槛 \(0.95127\) 仍要求 \(r(n)\le0.025630\)。这只限制触发相应充分判据的可能性。

## 4. 中性轴移的联合上界

在周期磁零空间令 \(U\) 为给定的轴向空间平移，\(Q=\Pi_0\)。移动中心接缝只差顶点规范变换，故在物理空间 \(Q,T,U\) 对易。令
\[
 q_t=Z_Q(t)/Z(t)=1/(8 f_t),\quad p=Z(2n)/Z(n)^2,\qquad
 R=\operatorname{ReTr}(UT^n)/Z(n),\quad V=(1-R)/p.
\]
\(f_t\) 是只取三个时间扭转时无扭转的概率，\(R_Q,V_Q\) 表示将迹限在中性块、分母也换成中性迹及纯度。由 \(I-\operatorname{Re}U\ge0\)，
\[
 q_n(1-R_Q)\le 1-R,\qquad p_Q=p\,q_{2n}/q_n^2,\qquad
 \boxed{\displaystyle V_Q\le \frac{q_n}{q_{2n}}V
       =\frac{f_{2n}}{f_n}\,\frac{1-R}{p}}.                       \tag{5}
\]
这只用同一几何的普通移缝与独立的三位中心热权，不需要联合采样平移加中心扭转。若 \(p+q_n\ge1\)，则 \(p q_{2n}\ge p-(1-q_n)^2\ge p q_n\)，故 \(V_Q\le V\)。特别地 \(p\ge1/2\) 时，中性真空给 \(q_n\ge p\)，条件自动成立。此处控制的是原 \(m=0\) 块，磁背景上的几何平移需另外核对扭转片的移动与补偿变换。

**不同时间圆无法直接代换。** 取 \(U\) 为 \(\mathbb Z_6\times\{1,2,3\}\) 第一坐标的循环移位。常数方向为真空。在 \(U=+1\) 的本征空间中取两根与真空正交的实单位向量，在 \(U=-1\) 的本征空间中另取两根，全部彼此正交。给 \(T^n\) 的真空本征值 1，前两根取 \(\varepsilon(1,8)\)，后两根取 \(\varepsilon(4,7)\)，其余方向均取 \(2\varepsilon\)。第二个模型交换两对本征值。若 \((8\varepsilon)^{1/n}<1/18\)，两个 \(T\) 都是逐项严格正的实对称正定核，因为去掉常数投影后算子范数小于 \(1/18\)。普通热迹在所有时长相同，且 \(1^2+8^2=4^2+7^2\) 使两个 \(R(2n)\) 相同，然而 \(R(n)\) 相差 \(4\varepsilon/Z(n)\)。这是对仅用正性、平移和普通热矩推断的反例，未宣称它来自 Wilson 作用。

## 5. 已存测量、联合预算与缺口

下表 \(h\) 为平移格数。前三行用同一个重算的名义 95% 工作事件。前两行各取四个单尾 \(R,p,f_n,f_{2n}\)，第三行只取 \(R,p\)。每尾 0.005，合计 0.05。点估列用于识别原档，其他列按保守方向舍入。

| \(\beta\) | \(L,n,h\) | 普通 \(p\) 点估 | \(R\) 下端 | \(p\) 下端 | \(q_n/q_{2n}\) 上端 | \(V_Q\) 上端 |
|---|---|---:|---:|---:|---:|---:|
| 2.299188 | 3,3,1 | 0.086710 | 0.901290 | 0.078631 | 0.487693 | 0.612215 |
| 2.510363 | 6,6,2 | 0.128421 | 0.868275 | 0.102543 | 0.582210 | 0.747887 |
| 2.299188 | 6,6,1 | 0.800711 | 0.933259 | 0.649846 | 1 | 0.102703 |

以[普通匹配缝合](../../../../scalar/mixed_paired_matched.md)、[原轴移下端算法](../../../../scalar/mixed_paired_character_cost.py)、[三向复测](../../../../scalar/mixed_paired_center_temper_data/replication.json)、[扩大空间的轴移和普通缝合](../../../../scalar/mixed_paired_expansion.md)为输入。第三行两次轴移原始点估为 1.01241 和 1.02707，超出物理范围，实际取两次下端中较低者。此选择只放宽首轮下端。原稿另有[单次扩盒比](../../../../scalar/mixed_paired_expansion.json)的 \(V_{\rm upper}=0.07764448\)，使用另一组尾预算，不能用作此表上端。所有统计值都依赖梯内平衡、慢模诊断及 Student 近似，重读归档不构成独立新采样。

另有 [\(\beta=2.510363,L=6,n=10,h=2\)](../../../../scalar/mixed_paired_scales.md) 的同圆轴移和[十步配分](../../../../scalar/mixed_paired_sewn_data/combined.json)，普通 \(p\) 点估 0.272286，原独立预算下 \(R\ge0.82052763,\ p\ge0.17112118\)。该行未加入上表的联合事件。

对 **\(\beta=2.299188,L=6,n=3\)**，[三步普通配分与三向扭转](../../../../scalar/mixed_paired_half_box_data/analysis.json)给 \(p=0.00053610,\ p_Q=0.022212\)，后者工作区间 \([0.01906,0.02588]\)。\(f_6/f_3\) 点估为 0.164237。[六向档案](../../../../scalar/mixed_paired_flux_temper_data/analysis.json)与[归一对照](../../../../scalar/mixed_paired_flux_temper.md)给 \(p_{W_-}=0.00058372\)，工作区间 \([0.00035404,0.00096241]\)，\(r(3)=5.8998,\ r(6)=0.0834\) 为点估。该六向归档单独反推 \(p_Q=0.02565\)，和三向复测共享普通配分，须保持来源分开。两组均未通过 (4)。检查原树归档的空间、时长、平移和耦合字段，未找到该三步短圆的非零几何轴移。六个方向的中心符号并不移动格点。六步轴移、另一格距的两格轴移、小空间三步轴移都不满足式 (5) 的同源条件。

在工作树根目录可只读复算表中三行，另核三步的两种归一。

~~~python
from math import exp, isclose
import json
from pathlib import Path
from scipy.stats import t

def load(name):
    return json.loads((Path("scalar") / name).read_text())

z = t.isf(.005, 15)

def low(r, df=15):
    return exp(r["log_ratio"] - t.isf(.005, df)*r["se_working"])

rep = load("mixed_paired_center_temper_data/replication.json")["geometries"]
for k in ("3", "6"):
    a = load("mixed_paired_matched_data/l" + k + ".json")
    f, g = [rep[k]["circles"][s]["readings"]["f"] for s in ("short", "long")]
    ratio = (g["mean"] + z*g["se"])/(f["mean"] - z*f["se"])
    x, p = a["axis_seam_lower_995"], low(a)
    print(k, x, p, ratio, ratio*(1-x)/p)

def big(name):
    return load("mixed_paired_expansion_data/" + name + ".json")

x = min(low(big("axis")), low(big("axis_repeat"), 11))
p = low(big("sewn"))
assert p > .5
print("expanded", x, p, (1-x)/p)
H = load("mixed_paired_half_box_data/analysis.json")
M = load("mixed_paired_flux_temper_data/analysis.json")
p = exp(H["ordinary3"]["log_ratio"])
f, g = [H["circles"][s]["readings"]["f"]["mean"] for s in ("3", "6")]
u, v = [M["circles"][s]["groups"]["all"]["observables"] for s in ("3", "6")]
q = 8*p*f*f/g
w = 8*p*v["eta"]["mean"]*u["f"]["mean"]**2/(u["eta"]["mean"]**2*v["f"]["mean"])
assert isclose(q, exp(H["neutral_moments"]["3"]["theta"][0]), rel_tol=1e-10)
assert isclose(w, M["purity_by_group_shared_ordinary"]["all"]["purity_point_raw"], rel_tol=1e-10)
print("half", p, q, w, g/f)
~~~

## 6. 从辅助谱回到同一指定相

如果在原轨迹的每个相关裸参数上都能给出足够好的同参数种子，且扩盒覆盖所提取的体积、物理速率统一为正，[直和嵌入式 (4)](../../../../scalar/mixed_paired_flux_gluing.md)给出 \(Z_Q(n)/\lambda_0^n\le e^{s(n)}\)。原周期等边圆 \(P=2an\) 的真实热端满足
\[
 \Pr_P(H\ge\epsilon)\le
 e^{-an\epsilon}\frac{Z(n)}{\lambda_0^n}
 \le 8 e^{-P\epsilon/2+s(n)}.
\]
第一步用 \(Z(2n)\ge\lambda_0^{2n}\)，第二步用八个电扇区各自不超过原中性迹。可令 \(\epsilon\downarrow0,\ P\epsilon\to\infty\)。这一步保证返回普通热端，避免把辅助磁背景直接认作原相。

对支撑最终可收缩的规范不变词，把中心接缝移到支撑外，词保持电通量。时间差杀去同态对角，带电首态即使趋近真空，仍由[同扇区次能级比较](../../../../scalar/local_flux_purity.md)及[分离四词的高热端控制](../../../../scalar/mixed_paired_thermal_profile.md)处理。依原次序先定 \(P\) 取格距极限，再沿所选体积提取。若由此在混合态对每个局域词的时间差得到速率 \(m>0\) 的长时上界，则其正谱在 \((0,m)\) 为零。测试任意支撑于该开窗的非负连续紧支函数，用 \(e^{-E}\) 的多项式一致逼近，有限时刻的有序 Gram 随相连续，故该测试的谱质量也随相连续。相测度全支撑将零积分提升为每个指定相的零值。时间差乘子在开窗不为零，再由[同一局域词目录的逐相稠密性](../../../../scalar/local_word_density.md)得到该相的空谱窗。只控制轴移亏量仍看不见平移不变态，不能代替这个全词步骤。

固定公开构造的[日程核对](../../../../scalar/mixed_paired_schedule.md)中 \(L=P_pD_m,\ n=L/2\)，裸端点可依赖体积。指名的 fundedRun 见证还有 \(\bar\beta>\exp(13.7)\)，因为其[原始阈值](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Price/Intent.lean#L122-L127)须对所有 \(x\ge\bar\beta\) 成立，而 \((\log13.7)^2>13.7/2\)。这个限制只针对该见证。表中两个温标耦合属于有限盒校准，尚缺原提取族上的统一种子或同等动力学输入。

## 原文核对

* [de Forcrand 与 von Smekal，第 2 页式 (5)–(6)](https://arxiv.org/pdf/hep-lat/0107018#page=2)给固定磁背景中关于时间扭转的电通量 Fourier 变换。这里取 \(\theta=0,\ N=2\)。[Aharony、Seiberg 与 Tachikawa，§6.2 末段](https://arxiv.org/pdf/1305.0318#page=44)给离散相位选择 \(e_i=n m_i\) 的解释。原文提供扇区配对，式 (2) 的唯一性来自上面的有限图论证。
* [Giusti 与 Meyer，第 2 页式 (4)–(5)](https://arxiv.org/pdf/1011.2727#page=2)把动量生成函数写成移位时间边界的配分比。[Della Morte 与 Giusti，式 (4.13)、(5.1) 和 (5.6)](https://arxiv.org/pdf/1012.2562#page=9)将中心零通量与动量投影共同使用。其[第 7 节模拟](https://arxiv.org/pdf/1012.2562#page=13)为 \(SU(3),\ \beta=5.7\)，无法填入上述 \(SU(2)\) 盒。
* 固定公开提交的[插入规范不变性与支架](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L94-L114)、[相测度全支撑](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L65-L80)及[有序读数依相连续](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Pages.lean#L140-L185)是最后一步的结构输入。这些输入本身不含统一正隙。
