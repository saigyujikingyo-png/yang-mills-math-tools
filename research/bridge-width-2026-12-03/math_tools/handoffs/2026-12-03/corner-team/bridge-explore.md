# 用一次整场的中点反向更新测普通热纯度

2026 年 12 月 3 日，发散线。目标为四维各向同性 \(SU(2)\) Wilson 普通热圆，\(\beta=2.299188,\ L^3\times m=12^3\times6\)。以下区分有限格定理、条件成本和可解模型。没有新 Wilson 轨迹，尚未实测本盒是否过线。

**建议先测一个量。** 令两条独立普通圆的完整场走一条由直连到交叉的路径。每对半步在中点移动空间边、时间边和内部场。保存路径权的对数，读 \(Y=\min(U,4)\)。起点保存原平移得分 \(s\)，目标为
\[
 E\left[Y+\frac{32483391617}{50325000000}s\right]\ \ge\ 0.9388345928.       \tag{1}
\]
只需原始双圆平衡。中间更新保持各自中点的平衡律即可。截断的偏差方向在任意有限步数都成立。路径质量另有一条只看换接得分相关性的上界，见 (8)–(10)。

[旧双圆插值](../../../../scalar/mixed_paired_sewn.md)给出同一物理几何，[独立多副本](../../../../scalar/mixed_paired_internal_replica.md)已在各窗分别独立平衡时消去中间配分的二矩项。[上轮证明线第 5 节](net-proof.md)已有固定四片的双臂路径乘积。这里放开四片，直接测一条路径的一次换接，并把**同一条路径上连续半步的负相关**保留下来。[原固定坐标的面积障碍](../net-orbit/SEAM.md)仍约束任何只在一色时间键内操作的版本。

## 1　允许所有保留链接运动的单路径读数

取两条普通 \(m\) 步圆，在一处时间切口保留两套独立的时间键。直连与交叉各含两副本的 \(6V\) 张缝面，\(V=L^3\)。半迹之和记作 \(C_d,C_c\)。记
\[
 W_t=W_0 e^{tS},\qquad S=\beta(C_c-C_d),\qquad
 Z_t=\int W_t,\quad \mu_t=W_t/Z_t,\quad p=Z_1/Z_0=Z(2m)/Z(m)^2 .
\]
未激活时间键的 Haar 积分为一。端点的空间片也在积分中。物理空间保留全部中心扇区。以下 \(Z_t\) 是插值配分，\(Z(m)\) 是普通圆配分。

把区间分为 \(N\) 段。第 \(j\) 段起点、终点、中心记作 \(a_j,b_j,t_j\)，半宽 \(h_j\)。从 \(X_0\sim\mu_0\) 出发，依次执行
\[
 Y_j\sim M_j(X_{j-1},\cdot),\qquad
 w_j=\exp\{h_j[S(X_{j-1})+S(Y_j)]\},\qquad
 X_j\sim K_j(Y_j,\cdot),\qquad U=\prod_{j=1}^N w_j .                \tag{2}
\]
其中 \(M_j\) 保持 \(\mu_{t_j}\)，\(K_j\) 保持 \(\mu_{b_j}\)，最后的 \(K_N\) 可取恒等。每个半步的指数权把 \(W_{a_j}\) 推到 \(W_{t_j}\)，再把 \(W_{t_j}\) 推到 \(W_{b_j}\)。积分消去各更新，严格有
\[
 EU=p,\qquad \mathcal A=E\sqrt{U/p}\le1,\qquad
 E(\sqrt U-\sqrt p)^2=2p(1-\mathcal A).                              \tag{3}
\]
以各更新的平稳反向核逆行，反向路径密度相对正向为 \(U/p\)，故 \(\mathcal A\) 是两条路径律的亲和度。无需生成反向路径。移动端片时，\(s\) 必须在起始两条普通圆上读取，可取它们原平移得分的平均。由 \(EY\le p\) 和[净门槛](../net-orbit/PROOF.md)第三节就得到 (1) 的充分性。

任取 \(B>1,\ Y_B=\min(U,B)\)。逐点比较 \((x^2-B)_+\) 与 \((x-\sqrt p)^2\)，前者除以后者的最大值为 \(B/(B-p)\)。因此
\[
 0\le p-EY_B\le\frac{2pB}{B-p}(1-\mathcal A),\qquad
 \operatorname{Var}Y_B\le 2p(\sqrt B+\sqrt p)^2(1-\mathcal A).          \tag{4}
\]
第二式用 \(|Y_B-p|\le(\sqrt B+\sqrt p)|\sqrt U-\sqrt p|\)。该读数总在 \([0,B]\)。若 \(\mathcal A\) 很小，截断可能丢掉几乎全部信号。还可反查 \(EY_B\le\sqrt{Bp}\,\mathcal A\)。例如 \(B=4\) 时，忽略平移项也要 \(\mathcal A\ge0.4694172964\) 才可能通过。

## 2　中点反向更新为什么有用

固定一段，省略下标。先在真正的中点律取 \(X\sim\mu_t\)，再取 \(Y\sim M(X,\cdot)\)。这里的中点平衡只用于分析。写 \(S_\pm=(S(X)\pm S(Y))/2\)。这一段从平衡左端出发的路径亲和 \(c\) 满足
\[
 c=\frac{E e^{-hS_-}}{\sqrt{E e^{-hS(X)}\,E e^{hS(X)}}}
 \ \ge\ c_{\rm stay}=\frac1{\sqrt{E e^{-hS(X)}\,E e^{hS(X)}}}.          \tag{5}
\]
两个边缘相同，故 \(E S_-=0\)，Jensen 给出不等式。只要换接得分有正概率改变，就是严格改善。这个比较针对单段平衡起点，不保证多段拼接时逐个替换任意更新都单调改善。

用 \(e^{-hS_-}\) 归一倾斜上述联合律得到 \(\nu\)，则
\[
 c^{-2}=E_\nu e^{hS_+}\, E_\nu e^{-hS_+}
       =E_{\nu\otimes\nu}\cosh[h(S_+-S'_+)].                         \tag{6}
\]
这说明应压低的是相邻两次得分的和。若 \(S_+\) 的振幅为 \(d>0\)，则
\[
 h^2\operatorname{Var}_\nu S_+\ \le\ c^{-2}-1\
 \le\frac{2(\cosh(hd)-1)}{d^2}\operatorname{Var}_\nu S_+ .
\]
展开偶次幂即可。小半宽时 \(1-c=\tfrac12h^2\operatorname{Var}(S_+)+O(h^3)\)。对固定有限格、固定中点核，\(\operatorname{Var}(S_+)=(\operatorname{Var} S+\operatorname{Cov}(S(X),S(Y)))/2\)，负相关直接受益。

### 可以落在真实 Wilson 场上的更新

把链接分成同色边不共面的若干组。中点给定其余场，一组内每条单位四元数 \(u\) 的条件律独立，密度正比于 \(e^{H\cdot u}\)。得分中与该边有关的一项为 \(D\cdot u\)，其中 \(D=\partial_t H\)。选择接缝两侧的空间链接可以直接改变原先的保留坐标。对 \(D\ne0\) 取 \(d_0=D/|D|\)，\(z=d_0\cdot u\)，\(u=z d_0+\sqrt{1-z^2}\,\omega\)。令 \(H_\parallel=H\cdot d_0\)，\(H_\perp=H-H_\parallel d_0\)。\(z\) 的密度正比于
\[
 \sqrt{1-z^2}\, e^{H_\parallel z}
 \frac{\sinh(|H_\perp|\sqrt{1-z^2})}{|H_\perp|\sqrt{1-z^2}},
 \qquad -1<z<1 .                                                   \tag{7}
\]
零处分式取连续值。记其分布函数为 \(F\)，将 \(z\) 换成 \(F^{-1}(1-F(z))\)。条件于 \(z\)，\(\omega\) 在二维球面上，沿 \(H_\perp\) 的投影 \(v\in[-1,1]\) 密度正比于 \(e^{|H_\perp|\sqrt{1-z^2}v}\)，方位角均匀。保留这个投影的条件分位数和方位角，在新 \(z\) 处反解。若 \(H_\perp=0\) 可保留 \(\omega\)。这给出保条件律的对合。分布函数反演的数值误差需另核，精确公式本身不要求接受率修正。

在逐边独立且其余坐标冻结的该组更新中，(7) 的反向分位配对使 (5) 的分子最大。固定其余坐标后，每条边的因子为 \(E[e^{-h|D|z/2}e^{h|D|z'/2}]\)。一个因子递减，另一个递增。反向分位使两因子的所有上水平集嵌套，逐层积分即达到最大值。此处不主张跨色或整场最优。

### 不用反解分布函数的四样本更新

实际建议先用这一版。对选中的每条边，除当前链接外，再从**同一条件热浴**独立抽 \(k-1\) 个候选。按 \(D\cdot u\) 给这 \(k\) 个链接排序，原链接的名次为 \(r\) 时换到 \(k+1-r\)。同分用独立连续随机数打破。首试可取 \(k=4\)。不需要知道分布函数或归一常数。

在条件平衡下，给定无序池，当前链接在池内均匀。反向名次是置换对合，故该步可逆。\(k=1\) 就是保留，\(k=2\) 恰是一次独立热浴。对固定其余坐标，(5) 分子的单边因子随整数 \(k\) **单调不降**。证明如下。对得分分布 \(P\) 记
\[
 J(P)=\max_{\gamma\in\mathcal C(P,P)}
       \int e^{-hz/2}e^{hz'/2}\,d\gamma(z,z'),
\]
其中 \(\mathcal C(P,P)\) 是两个边缘均为 \(P\) 的耦合集。合并两个最优耦合，说明 \(J\) 是 \(P\) 的凹函数。反向名次恰在经验分布 \(\widehat P_k\) 上取得上述最大值。\(k+1\) 样本的经验分布是全部留一经验分布的平均，凹性给 \(EJ(\widehat P_{k+1})\ge EJ(\widehat P_k)\)。同色边的这些条件因子相乘，改善仍成立。特别地，替换一组空间保留边时，四样本反向更新的单段亲和不小于相同组的一次独立刷新。结论比较单次更新，未把四样本的成本与三次逐次整场热浴等同。

一个名次效应的精确标尺是均匀得分 \(Z\in[0,1]\)。偶数 \(k\) 时，反向名次前后的相关系数为 \(-(k-2)/(k+1)\)。对 \(i\le k/2\) 用均匀次序统计量的 \(E[Z_{(i)}Z_{(k+1-i)}]=i(k+2-i)/[(k+1)(k+2)]\)，对称求和即得。\(k=4\) 为 \(-.4\)，故这一单边模型的 \(\operatorname{Var}(S_+)\) 只有独立刷新的 \(60\%\)。Wilson 条件得分一般不均匀，上述凹性结论仍然有效。

实际可在每个中点遍历全部颜色。触及缝面的空间边及两套时间边做反向名次更新，其余边作条件热浴。选一半概率走正序、一半走倒序可使整扫可逆。段末 \(K_j\) 另走这样的正反随机整场热浴，或其他可逆更新。任何预先固定的有限次数都保持 (3)。只对单色有局部比较，整扫的成败由 (4)–(6) 及下节检验。

## 3　同一条连续路径的误差不能直接相乘

令 \(u_t=\sqrt{\mu_t}\) 相对于共同 Haar 底测度。记 \(\widehat M_j=u_{t_j} M_j u_{t_j}^{-1}\)、\(\widehat K_j=u_{b_j} K_j u_{b_j}^{-1}\)，算子约定作用在函数上。二者是普通 \(L^2\) 收缩。以下为简洁起见均取可逆核。置 \(x_0=u_0,\ y_j=\widehat M_j x_{j-1},\ x_j=\widehat K_j y_j\)。在 (2) 的每一个半步乘平方根权，端点的密度平方根逐个消去，得
\[
 \mathcal A=\langle x_N,u_1\rangle,\qquad
 c_j=\langle u_{a_j},\widehat M_j u_{b_j}\rangle .
\]
记
\[
 R=\prod_j c_j,\quad r_j=\prod_{i>j}c_i,\quad
 g_j=\widehat M_j u_{b_j}-c_j u_{a_j},\qquad
 \langle g_j,u_{a_j}\rangle=0,\quad \|g_j\|^2\le1-c_j^2 .
\]
只涉及上一步段末核的方向 \(g_j\)。在原概率空间上它对应
\[
 \frac{g_j(x)}{u_{a_j}(x)}
 =E_{M_j(x,\cdot)}\sqrt{\frac{w_j(x,Y)}{Z_{b_j}/Z_{a_j}}}-c_j .
\]
局部归一 \(Z_{b_j}/Z_{a_j}=E_{\mu_{a_j},M_j}w_j\)。实际估 (1) 时不必计算任何这样的局部归一。

**有限记忆检验。** 任取整数 \(L_*\ge0\)，写
\[
 D_*=\sum_{j=2}^N r_j^2\sum_{m=1}^{L_*}\|\widehat K_{j-1}^{\,m}g_j\|^2,
 \qquad T_*=\sum_{j=2}^N r_j\|\widehat K_{j-1}^{\,2L_*+1}g_j\| .
\]
则不假设谱隙就有
\[
 \boxed{\quad |\mathcal A-R|\le\sqrt{(1-\mathcal A^2)D_*}+T_* .\quad}   \tag{8}
\]
每个平方范数是对应方向的平稳偶数时滞相关，也可在一个段末平衡场发出两条独立分支，各走规定步数后各自独立做下一段的中点更新，交乘局部平方根权的中心化读数。有限尾项显式保留。用短链估了前几项就忽略后续记忆没有这个保证。

**证明。** 展开 \(\langle x_j,u_{b_j}\rangle=c_j\langle x_{j-1},u_{a_j}\rangle+\langle x_{j-1},g_j\rangle\) 得
\(\mathcal A-R=\sum_{j\ge2}r_j\langle y_{j-1},\widehat K_{j-1}g_j\rangle\)。
写 \(P=\widehat K_{j-1}\)。分解
\[
 P=(I-P^2)\sum_{\ell=0}^{L_*-1}P^{2\ell+1}+P^{2L_*+1}.
\]
对第一个乘积插入两份 \(\sqrt{I-P^2}\) 后用 Cauchy。因 \(|z|\le1\) 时
\((1-z^2)(\sum_{\ell=0}^{L_*-1}z^{2\ell+1})^2\le\sum_{m=1}^{L_*}z^{2m}\)，
谱分解控制 \(g_j\) 一侧。另一侧平方和至多
\(\sum_i(\|y_i\|^2-\|x_i\|^2)\le1-\|x_N\|^2\le1-\mathcal A^2\)。
余项用 \(\|y_i\|\le1\) 即得 (8)。

**条件成本。** 若只在这些方向上有
\[
 \sum_{m\ge1}\|\widehat K_{j-1}^{\,m}g_j\|^2\le d_*(1-c_j^2),
\]
则令 \(L_*\to\infty\) 并用 \(\sum_jr_j^2(1-c_j^2)=1-R^2\) 得
\[
 1-\mathcal A\le(\sqrt{1+d_*}+\sqrt{d_*})^2(1-R).                    \tag{9}
\]
这是把 \(|\mathcal A-R|\le\sqrt{d_*(1-\mathcal A^2)(1-R^2)}\) 视作 \(\sqrt{1-\mathcal A}\) 的二次不等式解出。若所有相关方向的谱支撑都在 \([-\rho,\rho]\)，\(\rho<1\)，可取 \(d_*=\rho^2/(1-\rho^2)\)，倍数为 \((1+\rho)/(1-\rho)\)。与这些方向正交的冻结旁变量不妨有本征值 1。

对 \(N\) 个等宽段，\(F(t)=\log Z_t\)，由 (5)
\[
 -\log c_j\le\frac{F(a_j)+F(b_j)}2-F(t_j)
 \le\frac{F'(b_j)-F'(a_j)}{4N}.
\]
最后一步对 \(F''=\operatorname{Var}_{\mu_t} S\) 使用三角形积分核。故
\[
 1-R\le\frac{\Delta}{4N},\qquad
 \Delta=F'(1)-F'(0)
 \le12\beta V\,I_2(6\beta)/I_1(6\beta).                              \tag{10}
\]
未激活缝的期望为零，活跃缝每面半迹期望由六钉条件均值上控，详见[原端点比较](../../../../scalar/mixed_paired_internal_replica.md)。因此若 \(d_*\) 有统一上界，沿单条路径用线性于 \(\beta V\) 的段数足以控制亲和损失。每段还须支付实际更新工作。这里没有证明生产点具有这个记忆上界。

本盒 (10) 给 \(\Delta\le42593.47\)。仅作成本标尺，假设 \(p=.95\)，不用平移项，\(B=4\) 时 (4) 的充分预算可取 \(1-\mathcal A<.00448085\)。即便 \(d_*=0\)，只用 (10) 仍需约 238 万段。实际改善必须来自中点反向更新的局部余量 (6) 或直接的有界读数 (1)。线性段数的粗界本身并不经济。

## 4　能算到底的模型及反向核查

取 \(V\) 个独立实高斯坐标，
\[
 W_0(x)\propto e^{-\|x\|^2/2},\qquad W_1(x)=p\,W_0(x-b\mathbf1),\qquad
 S=\log p+b\sum_i x_i-Vb^2/2 .
\]
插值窗的均值为 \(tb\mathbf1\)，协方差为单位阵。取 \(n=2N\) 个等长半步，所有中点与段末在当前窗做
\[
 x\longmapsto tb\mathbf1+\rho(x-tb\mathbf1)+\sqrt{1-\rho^2}\,\xi ,
 \qquad \xi\sim N(0,I).
\]
这是可逆的。初始涨落方差为 1，半步间相关为 \(\rho^{|\ell|}\)。于是
\[
 \log(U/p)\sim N(-v/2,v),\quad
 v=\frac{Vb^2}{n^2}\left[n+2\sum_{\ell=1}^{n-1}(n-\ell)\rho^\ell\right],
 \qquad \mathcal A=e^{-v/8}.
\]
均值由 \(EU=p\) 确定。令 \(r=\log(B/p)\)，则
\(EY_B=p\,\Phi((r-v/2)/\sqrt v)+B\,\Phi(-(r+v/2)/\sqrt v)\)。
当 \(\rho=-1\) 时，每个中点绕当前均值作反射，两个半步的噪声完全抵消，任意偶数 \(n\) 均有 \(U=p\)，与体积无关。这个例子没有混合，却能无噪声地测比率。

以 \(V=1728,\ p=.95,\ b=1,\ B=4,\ n=4096\) 为例，所有数都是模型期望。

| \(\rho\) | \(v\) | \(\mathcal A\) | \(EY_4\) |
|---:|---:|---:|---:|
| 1 | 1728 | \(1.5574\,10^{-94}\) | \(1.1620\,10^{-95}\) |
| .95 | 16.37485 | .1291403 | .0800335 |
| 0 | .421875 | .9486320 | .9442909 |
| −.95 | .0108688 | .9986423 | .9500000 |
| −1 | 0 | 1 | .9500000 |

只用 128 个半步，\(\rho=-.95\) 得 \(EY_4=.9453643\)，独立刷新得 .1221139。这个模型说明仅看更新的绝对谱半径会漏掉有用的反向配对。先按两半步合并再用 (5)–(9)，负相关可以进入单段 \(c_j\)。

**Wilson 的两条反向核查。**

1. 若始终只改变两套时间键的一色，其他坐标在正反路径中原样保留，则路径亲和至多为两端保留坐标边缘的亲和。即使选了无限多中间窗，也不能靠这种办法逃离[一色面积上界](../net-orbit/SEAM.md)。两套时间键中未激活的一套是独立 Haar。把两套保留色投影到上界所用的共同坐标时，需对两端使用同一投影，不能按标签挑活跃者。可取第一副本直连的保留偶键，交叉端这些键是独立 Haar。原星证明所需的上端独立规变仍保持它们，直连端的 \(E W^{-1/12}\le1\) 不变，故同样有 \(\mathcal A\le .79^{V/24}\)。这条论证未判定同时移动两色时间键的效果。
2. 在 Wilson 有限偶格，单个中点不能像上述高斯例那样令 \(S(X)+S(Y)\) 恒定且比率非一。在两套时间键上共同乘空间棋盘中心号，每张缝面改号，因而 \(S\) 的本质取值范围以零为中心。各中点的密度处处正，取值范围不变。若同边缘的 \(S(X)+S(Y)=a\) 恒定，取本质上下端立得 \(a=0\)。由 (2) 这段的配分比只能为一。整段单中点时，\(\beta>0\) 的普通 Wilson 转移至少有两个正热权，故 \(p<1\)。正热权可由电卷积在各有限表示上的正乘子与可逆磁乘法推出，Gauss 不变子空间除常数外还含基本面迹。这个反例不排除接近抵消，或不同段之间抵消。

## 5　最小复算

从项目根运行这一命令，只读本页，不写文件。依赖 Python、NumPy、SciPy。除高斯表外，再对有限状态可逆链直接枚举算子乘积，核对 (3)、(5)、(6)、(8) 和无限和版本。模型和有限矩阵校验没有替代真实 Wilson 起点、保平衡更新的实现验证或抽样误差控制。

    python3 -B -c 'from pathlib import Path; p=Path("math_tools/handoffs/2026-12-03/corner-team/bridge-explore.md"); exec(compile(p.read_text().rsplit("~~~python\n",1)[1].split("~~~",1)[0],str(p),"exec"))'

~~~python
import math
from itertools import product
import numpy as np
from scipy.special import ndtr, ive

mass=np.array([.2,.5,.3])
score=np.array([-1.5,.1,2.])
old=0.
for k in range(1,9):
    pair=np.zeros((3,3))
    for sample in product(range(3),repeat=k):
        idx=sorted(sample)
        prob=np.prod(mass[idx])/k
        for i,j in zip(idx,idx[::-1]): pair[i,j]+=prob
    assert np.max(abs(pair-pair.T))<1e-12
    assert np.max(abs(pair.sum(1)-mass))<1e-12
    if k==2: assert np.max(abs(pair-np.outer(mass,mass)))<1e-12
    now=np.sum(pair*np.exp((score[None,:]-score[:,None])/2))
    assert now>=old-1e-12
    print('pool, affinity numerator',k,now)
    old=now
    if k%2==0:
        cross=2*sum(i*(k+2-i) for i in range(1,k//2+1))/(k*(k+1)*(k+2))
        assert abs(12*cross-3+(k-2)/(k+1))<1e-12

V,p,b,B=1728,.95,1.,4.
beta=2.299188
theta=1-2*.03158*(1-.03158)
Delta=12*beta*V*ive(2,6*beta)/ive(1,6*beta)
eps=(p-theta)*(B-p)/(2*p*B)
print('threshold, endpoint bound, sufficient loss, N',theta,Delta,eps,math.ceil(Delta/(4*eps)))
def gauss(n,rho):
    v=V*b*b/n**2*(n+2*math.fsum((n-j)*rho**j for j in range(1,n)))
    if v==0: return v,1.,p
    r=math.log(B/p)
    cap=p*ndtr((r-v/2)/math.sqrt(v))+B*ndtr(-(r+v/2)/math.sqrt(v))
    A=math.exp(-v/8)
    assert 0<=p-cap+1e-14 and p-cap<=2*p*B/(B-p)*(1-A)+1e-14
    return v,A,cap
for n in (128,4096):
    for rho in (1,.95,0,-.95,-1):
        print(n,rho,gauss(n,rho))
assert gauss(128,-.95)[2]>theta>gauss(128,0)[2]

rng=np.random.default_rng(20261203)
def kernel(u):
    # Reversible independent uniform proposal with a positive refresh component.
    pi=u*u
    P=np.minimum(1,pi[None,:]/pi[:,None])/len(u)
    P+=np.diag(1-P.sum(1))
    P=.8*P+.2*pi[None,:]
    H=u[:,None]*P/u[None,:]
    assert np.max(abs(H-H.T))<1e-12
    return P,H
def check(N):
    size=11
    base=np.exp(rng.normal(size=size))
    S=rng.normal(size=size)
    S-=math.log((base@np.exp(S))/base.sum())+.06
    Z=lambda t:base@np.exp(t*S)
    u=lambda t:np.sqrt(base*np.exp(t*S)/Z(t))
    h=.5/N
    x=u(0.)
    a=x*x
    sq=a.copy()
    rows=[]
    C=[]
    prev=None
    for j in range(N):
        left,mid,right=u(j/N),u((j+.5)/N),u((j+1)/N)
        M,H=kernel(mid)
        K,J=kernel(right)
        joint=mid[:,None]**2*M
        plus=(S[:,None]+S[None,:])/2
        minus=(S[:,None]-S[None,:])/2
        c=left@H@right
        denom=math.sqrt((mid**2@np.exp(h*S))*(mid**2@np.exp(-h*S)))
        nu=joint*np.exp(-h*minus)
        assert 1/denom<=c+1e-12 and abs(c-nu.sum()/denom)<1e-12
        nu/=nu.sum()
        assert abs(1/c**2-(nu*np.exp(h*plus)).sum()*(nu*np.exp(-h*plus)).sum())<1e-12
        C.append(c)
        g=H@right-c*left
        assert abs(left@g)<1e-12
        if prev is not None:
            P=prev
            pg=P@g
            inv=np.linalg.solve(np.eye(size)-P@P+np.outer(left,left),pg)
            D=pg@inv
            finite=sum(np.linalg.norm(np.linalg.matrix_power(P,l)@g)**2 for l in (1,2))
            tail=np.linalg.norm(np.linalg.matrix_power(P,5)@g)
            rows.append((j,D,finite,tail))
        prev=J
        x=J@H@x
        e=np.exp(h*S)
        a=(((a*e)@M)*e)@K
        sq=(((sq*np.sqrt(e))@M)*np.sqrt(e))@K
    A=x@u(1.)
    R=np.prod(C)
    assert abs(a.sum()-Z(1.)/Z(0.))<1e-12
    assert abs(A-sq.sum()/math.sqrt(a.sum()))<1e-12
    D=Ds=T=0.
    for i,d,finite,tail in rows:
        rr=np.prod(C[i+1:])
        D+=rr**2*d
        Ds+=rr**2*finite
        T+=rr*tail
    assert abs(A-R)<=math.sqrt(max(0,(1-A*A)*Ds))+T+1e-12
    assert (A-R)**2<=(1-A*A)*D+1e-12
    print('finite-state segments, A, R, D, D2, tail',N,A,R,D,Ds,T)
for N in (1,2,5,16,41): check(N)
~~~
