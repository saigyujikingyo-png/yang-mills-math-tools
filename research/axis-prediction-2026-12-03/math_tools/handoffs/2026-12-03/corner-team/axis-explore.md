# 扩盒时保留空间扇区内部的两片相关

2026 年 12 月 3 日。固定普通各向同性 \(SU(2)\) Wilson，半迹，短时间 n，待伸空间边 L 为偶数，\(s=L/n>1\)，伸到整数 \(bL,\ b>1\)。[单张中心扭转](../../../../scalar/mixed_paired_shape_bootstrap.md)已经能保留一个扇区标签。这里再保留**同一扇区内两片的联合分布**。它严格改善首轴分母，有一个有限群 Wilson 例能越过旧条件。三个生产盒都可以给出确定性正改善，但下端很小。六格三步的旧数值还能排除一整类低分辨率方案。

## 1　正扭转积分给出各扇区联合表

沿用[普通矩形的轴交换](../../../../scalar/mixed_paired_renyi_aspect.md)。\(w\) 是原空间的 n 步热概率。换成沿第 i 根空间轴传播，原时间 n 成为横截面的一根轴，令转移为 D，\(K=D^{L/2}/\sqrt{\operatorname{Tr}D^L}\)，\(z\) 是 \(K^2\) 的特征值。写 \(M_z(b)=\sum z_j^b\)。轴交换给
\[
 Q_{\rm new}=\frac{M_w(sb)}{M_z(b)^s},\qquad Q_{\rm old}=M_w(s).
 \tag{1}
\]
当 \(s=b=2\) 时分子可直接用原空间三圆 \(p_n^2p_{2n}\)，\(p_n=Z(2n)/Z(n)^2\)。后续轴只在同一真实几何上用新输入，缺数据时可回到[变长双时间更新](../adaptive-seed/GROWTH.md)。

任选换轴后切面上的中心子群 \(G\le(\mathbb Z_2)^3\)。全群指三张 **含 i** 的扭转面 \(i0,ij,ik\)。后两张在原时间表述属磁扭转，不把它们当成原时间 w 的共同电标签。令 \(U_g\) 为该群的作用，\(\Pi_e=|G|^{-1}\sum_g\chi_e(g)U_g\)。令
\[
 a_g=\operatorname{Tr}(K^2U_g)=Z_g/Z,\qquad
 q_e=\operatorname{Tr}(\Pi_e K^2),\qquad
 dJ_g(X,Y)=K(X,Y)K(X,gY)\,dX\,dY/a_g .
\]
两片相隔 \(L/2\)。这是每一种扭转分别取正权的原作用。可以将接缝移到一条臂的末端。全程在未破坏 Gauss 投影的空间取迹。[端面亲和及群投影](../../../../scalar/mixed_paired_endpoint_symmetries.md)

在两张片上使用同一组非负、规范及 G 不变的分箱权 \(p_a(X)\)，\(\sum_{a=1}^m p_a=1\)，可用硬箱或概率分箱。写 \(V_a=\sqrt{p_a}\) 为乘法算子。令
\[
 P_e(a,c)=\|V_a\Pi_e K V_c\|_{\rm HS}^2
   =\frac1{|G|}\sum_g\chi_e(g)\,a_g\,E_{J_g}[p_a(X)p_c(Y)],
 \qquad B_e(a,c)=\sqrt{P_e(a,c)} .                              \tag{2}
\]
第二式在迹内用 \(V_a\) 与投影对易、\(\Pi_e^2=\Pi_e\)，再展开一次投影即得。表项非负，总和为 \(q_e\)。分箱只读换轴后两片上的切向边，片外环境仍按原权积分。

对整数 \(k\ge2\)，
\[
 \boxed{M_z(k)\le U_k:=\sum_e\operatorname{tr}[(B_eB_e^\top)^k]} .
 \tag{3}
\]
对每个 \(\operatorname{Tr}[(\Pi_e K)^{2k}]\) 在相邻位置插入 \(\sum_a V_a^2=I\)，得到 \(2k\) 个分块相乘的循环迹。按 Schatten \(2k\) 阶 Hölder，再用 Hilbert–Schmidt 范数上控每块。所得非负数求和即为 (3)，因为 \(B_e\) 对称。若只把所有中心标签合并，相同证明取 \(G=\{1\}\)，仅用一个普通盒。特别地
\[
 U_2=\sum_e\left[q_e^2-
 2\sum_{a<a',\ c<c'}\det B_e[\{a,a'\},\{c,c'\}]^2\right] .        \tag{4}
\]
这是二阶子式的 Cauchy–Binet 公式。任一非零扇区内两片分箱不独立，至少有一个严格扣项。旧中心碰撞只保留 \(\sum q_e^2\)。在 \(1<b<2\) 对每个扇区作对数凸插值，得 \(M_z(b)\le\sum_e q_e^{2-b}(\operatorname{tr}[(B_e B_e^\top)^2])^{b-1}\)。其他非整数阶可在相邻整数间同样插值。不需要假定任意实阶的分块范数压缩。

## 2　两箱的一行式与无需抽样的正下限

取换轴后切面上的实函数 \(|f|\le1\)，对 G 不变，关于一根等长旁轴的半周期平移为奇，该平移在物理空间与 G 对易。取 \(p_\pm=(1\pm f)/2\)。记 \(c_g=E_{J_g} f(X)f(Y)\)，\(d_e=|G|^{-1}\sum_g\chi_e(g)a_gc_g\)。各扇区单侧均值为零，故 \(P_e(\pm,\pm)=(q_e+d_e)/4,\ P_e(\pm,\mp)=(q_e-d_e)/4\)。因此
\[
 \boxed{M_z(2)\le\sum_e(q_e^2-d_e^2/2)
 =\frac1{|G|}\sum_g a_g^2(1-c_g^2/2).}                           \tag{5}
\]
普通盒一项就可单独扣回 \(c_1^2/(2|G|)\)。在 \(1<b\le2\)，由分扇区插值、\((1-y)^{b-1}\le1-(b-1)y\) 和 Cauchy，
\[
 M_z(b)\le\sum_e q_e^b-\frac{b-1}{2|G|^{b-1}}c_1^2 .              \tag{6}
\]
确实 \(\sum d_e=c_1,\ \sum_{q_e>0}q_e^{2-b}\le |G|^{b-1}\)。零扇区直接略去。若只为改进原先的 1，取平凡 G 可保留整项。

**实际 Wilson 的 \(c_1\) 有下端。** 三根原空间轴记为 \(i,j,k\)。取 \(L\ge4\) 偶，\(n\ge2\)，两根旁轴也长 L。取原空间基本方环的实半迹
\[
 f=(P_{jk}(v)-P_{jk}(v+Le_j/2))/2,\quad
 c=\frac3{(4+6\beta)(3+12\beta)},\qquad R_\beta=\frac{(1+4/\beta)^4-1}{4}.
\]
写 \(W_h=\operatorname{Tr}(D^{L-h} fD^h f)/\operatorname{Tr}D^L\)，故 \(c_1=W_{L/2}\)。各释放方环起点的一根 j 边。两根 j 边相差半周期，未被同一基本面同时使用，给定其余边后独立。每个半迹是相应四元数的一条单位线性坐标。[倾斜 Haar 协方差](../../../../scalar/shear_temporal_noise.md)给 \(W_0\ge c/2\)。

用[同圆反热一步](../../../../scalar/shear_charged_inverse.md)式 (1)–(2)。原方环取四边多仿射延拓，共轭边作线性共轭。每条边加独立坐标方差 \(1/\beta\) 的高斯变量，给定原场后，含 h 条噪声边的项对每个坐标贡献 \(4^{h-1}\beta^{-h}\)，支撑不同则正交。四边和为 \(R_\beta\)。两方环无公共边，差的一半费用 \(R_\beta/2\)。于是
\[
 W_{-1}\le W_1+R_\beta/2\le W_0+R_\beta/2 .
\]
这里换轴后的横截面可能有长度二或三。所用逆一步只需单步核 \(m(X)e^{\beta X\cdot Y}m(Y)\)、Gauss 平均及正热迹。高斯分解和迹配对不需横截面二着色。长度二时仍按两根正向边和两个面分别计入，每个出现的 j 边仍只在每个面上出现一次，条件场强不超过 \(6\beta\)。

以 \(\lambda_i^L|f_{ij}|^2/Z_L\) 为权，\(W_h\) 是 \((\lambda_j/\lambda_i)^h\) 的矩。归一后对逆比用凸函数 \(y^{-L/2}\) 的 Jensen，
\[
 \boxed{ c_1\ \ge\ d_*=\frac c2\left(\frac{c}{c+R_\beta}\right)^{L/2}>0 .} \tag{7}
\]
这给出被省略的熵 \(-\log M_z(b)\) 的严格正下限，且不带横截体积。取 \(G=\{1\}, b=2\)，\(-\log M_z(2)\ge1-M_z(2)\ge d_*^2/2\)。以下把 \(\beta=2.299188\) 视为精确小数，向下舍入。

| 空间盒 | \(n=L/2\) | \(d_*\) 下端 | 无标签二阶熵下端 |
|---|---:|---:|---:|
| \(4^3\) | 2 | \(4.3684\,10^{-10}\) | \(9.5417\,10^{-20}\) |
| \(6^3\) | 3 | \(1.7393\,10^{-13}\) | \(1.5126\,10^{-26}\) |
| \(12^3\) | 6 | \(1.0979\,10^{-23}\) | \(6.0272\,10^{-47}\) |

相同计算适用于后一根轴尚未伸长且仍有等长旁轴的矩形。只剩两根更长旁轴时，可另按其真实偶周期选两张不相交的面。**这项原作用正改进随 L 指数缩小，尚不能支付生产点的启动缺口。**

## 3　最小例能过线，六格三步有容量障碍

取二维 \(\mathbb Z_2\times\mathbb Z_2\) 格规范模型，各基本面给两个因子独立的 Wilson 权 \(e^{\beta_a U_{p,a}}\)。在 \(n\times L\) 周期上，每个因子的两种热权为 \(1,(\tanh\beta_a)^{nL}\) 再归一。直接展开 \(\prod(1+U_p\tanh\beta_a)\)，逐边求和后只有全空、全满两种表。同样在带上固定端面绕线，带核只含常数和两端符号之积。取面积幂为 \(1/99,1/9\)，两方向的概率谱均为 \((.99,.01)\otimes(.9,.1)\)。

只用第一个因子的中心扭转为 G，用第二个因子的端面绕线作二箱。该绕线对第一个因子不变，在第二个因子的翻转下为奇。每个扇区的剩余两态半圆核在绕线坐标中为
\[
 \frac12\begin{pmatrix}\sqrt{.9}+\sqrt{.1}&\sqrt{.9}-\sqrt{.1}\\
 \sqrt{.9}-\sqrt{.1}&\sqrt{.9}+\sqrt{.1}\end{pmatrix}.
\]
分块取绝对值无损失。\(s=b=2\) 给 \(p=.803764,\ M_w(4)=.630343108324\)。旧一位中心分母上界 .9802，(5) 给 .803764，首轴的保证数从 **.65606612 提至 .97570809**，跨过[六步倍长后第一轴所需的 .93421332](../../../../scalar/mixed_paired_shape_bootstrap.json)。这里仅检验首轴代数，二维例没有后两根空间轴。它也不替代四维 \(SU(2)\) 数据。

**可证伪的分箱容量。** 每个扇区的 \(B_eB_e^\top\) 至多 m 个非零本征值，所有扇区合计迹一。令 \(N=m|G|\)。对 (3) 及其相邻实阶插值，分母保证的上界 \(U_b\ge N^{1-b}\)。分子即使全部实测仍有 \(M_w(sb)\le Q_{\rm old}^b\)。故该路线能给出的保证数满足
\[
           M_w(sb)/U_b^s\le N^{s(b-1)}Q_{\rm old}^b.               \tag{8}
\]
若 \(N^s Q_{\rm old}\le1\)，任何首轴倍率 \(b>1\) 都不能使保证数超过原矩。此处界的是方法输出，真实分母仍可更小。

重读[六格三步普通缝合](../../../../scalar/mixed_paired_half_box_data/ordinary3.json)，\(\log p_3=-7.53119909,\ {\rm SE}=0.05068488\)。按 15 自由度单尾 0.025 的工作上端，\(p_3<0.0006\)。在该有限抽样前提下，\(N\le40\) 的首轴方案全部卡住，包含全八中心标签再配最多五箱。若只做倍长 \(b=2\)，要使下保证数过 \(1/2\) 必须 \(N>1/(\sqrt2\,p_3)>1178.5\)，即使八扇区都用上也至少需要 **148 箱**。这不排除其他原作用比较或更冷的起始圆。

## 4　两个档案能检查什么

* [六向扭转档案](../../../../scalar/mixed_paired_flux_temper_data/analysis.json)的实标签按 \(01,02,03,23,31,12\) 排列。对每个 i 保留只有 \(i0,ij,ik\) 可翻的八种标签。平均等价 i 和旁轴交换，再除未扭转计数。\(6^3\times3\) 按是否翻 \(i0\)、另两位的重量 \(0,1,2\)，两行原始比约为 \((1,1.03183,1.02506)\) 与 \((.04415,.04472,.03940)\)。前行超过一说明抽样噪声可见。未把截成一的数当成置信上端。标签档没有配套扇区内对片读数。
* [十二格六步普通双圆](../../../../scalar/mixed_paired_fixed_anchor_probe.md)的 24 个独立外根保留两个副本、原时间 1 和 4 的全部正向空间边。以第 i 空间轴作传播，原先已存片内的 \(jk\) 方环完全位于新切面。两片相隔六格。每根内对四份场、三根 i、两种旁移和全平移等权平均，根间计算标准误。式 (7) 的 f 给 \(c_1=-0.00000971\pm0.00016197\)，再看二值 \(\operatorname{sign} f\) 给 \(0.00040992\pm0.00261208\)。这是复用旧根的探索读数，两项都无法从误差中分辨正号。未把位置、同根副本或两片当作独立样本。

真正后续的可检验条件为 (1) 的分子下端大于下一步所需的 \(T\,U_b^s\)，其中 \(U_b\) 用同一次空间换轴的联合表估计。可直接比较两个嵌套分箱的结果，细化不会增大整数阶上端，因为按粗箱分组后仍可在细箱矩阵上再做一次分块 Hölder。有限样本中需要对同一批表项做联合误差控制，事后选箱或直接将平方点估当作置信扣项都无效。

## 5　复算

从项目根执行下列 Python 块，依赖 NumPy，不写文件。前三个下端、最小例与容量用有理数检查，旧根先对照原散列。

~~~python
from fractions import Fraction as F
from pathlib import Path
import json, hashlib, math
import numpy as np
base=Path('scalar')
be=F('2.299188')
c=3/((4+6*be)*(3+12*be))
R=((1+4/be)**4-1)/4
for L,lo in [(4,'9.5417e-20'),(6,'1.5126e-26'),(12,'6.0272e-47')]:
    d=c/2*(c/(c+R))**(L//2)
    assert d*d/2>F(lo)
    print(L,float(d),float(d*d/2))
q=lambda v:v*v+(1-v)**2
j=lambda v:v**4+(1-v)**4
v,w=F(99,100),F(9,10)
p,J=q(v)*q(w),j(v)*j(w)
assert J/q(v)**2 < F('.657') < F('.93421332') < J/p**2
assert 40**2*F('.0006')<1 and (147*8*F('.0006'))**2<F(1,2)
z=json.loads((base/'mixed_paired_half_box_data/ordinary3.json').read_text())
assert math.exp(z['log_ratio']+2.132*z['se_working'])<.0006
z=json.loads((base/'mixed_paired_flux_temper_data/analysis.json').read_text())
C=z['circles']['3']['pooled_real_twist_counts']
for t in (0,1):
    for k in (0,1,2):
        ids=[(t<<i)+(m<<3) for i in range(3) for m in range(8)
             if m.bit_count()==k and not ((m>>i)&1)]
        print(t,k,sum(C[j] for j in ids)/len(ids)/C[0])
p=base/'mixed_paired_fixed_anchor_probe_data'
dig=json.loads((p/'data_sha256.json').read_text())
def mul(a,b):
    sc=(a*b*[1,-1,-1,-1]).sum(-1,keepdims=True)
    return np.concatenate((sc,a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]
                           +np.cross(a[...,1:],b[...,1:])),axis=-1)
def read(r):
    f=p/f'root{r:02d}.f64'
    assert hashlib.sha256(f.read_bytes()).hexdigest()==dig[f.name]
    u=np.fromfile(f,dtype='<f8').reshape(4,12,12,12,3,4)
    row=[]
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        a,b=u[...,j,:],u[...,k,:]
        face=(mul(a,np.roll(b,-1,3-j))*mul(b,np.roll(a,-1,3-k))).sum(-1)
        for l in (j,k):
            x=(face-np.roll(face,6,3-l))/2
            row.append([(y*np.roll(y,6,3-i)).mean() for y in (x,np.sign(x))])
    return np.mean(row,0)
rows=np.array([read(r) for r in range(24)])
print(rows.mean(0),rows.std(0,ddof=1)/np.sqrt(24))
~~~
