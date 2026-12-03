# 普通热圆的双臂平方与分动量纯度门槛

沿用[原平移证明](../axis-orbit/PROOF.md)和[动量细分](../orbit-angle/ORBIT.md)。四维纯 SU(2) 周期 Wilson 格的实际起点为 \(12^3\times6\)，\(\beta=2.299188\)，短圆改到 8 步。全程保留 Gauss 投影及全部中心扇区。下文证明有限格上的充分条件。现有存档能核对平移一项，还没有同对的双臂或换接读数。

**最小联合目标。** 从两个独立普通圆出发，按第 4 节作有限步可逆换接。设 \(J_1\) 为末态两臂标签不同的指示数或其条件均值，\(s\) 为初始普通圆上的平移得分，满足 \(E s\le\sum_d\lambda_d q_d\)。只需同一批样本的一条上端
\[
 E[4(1-2J_1)-s]\ \le\ \tau,\qquad \tau=4c(1-c)=.1223308144,\quad c=.03158. \tag{1}
\]
其中 \(s\) 可直接取原始单圆得分乘 1.290，更细的五个系数见表。固定保留场直接换缝的成功率已被[面积上界](../net-orbit/SEAM.md)排除到极小量。需要能移动保留场的更新或分段路径。以下各款均以真实平衡普通圆起点为前提。

## 1. 单侧平方直接替代前缀和

令 \(K=T^{m/2}\)，\(Z=\operatorname{Tr}T^m\)，\(\psi=K/\sqrt Z\)，\(J=\psi^2\)，边缘为 \(\rho\)，\(p_x(y)=J(x,y)/\rho(x)\)。所有端片积分取概率 Haar。记 \(w_i=\lambda_i(T)^m/Z\)，\(r=1-w_0\)，\(p=\sum_iw_i^2\)。\(\Pi\) 对第二片作三轴偶平移平均，\(q=\|(I-\Pi)\psi\|^2\)。给定任一非负、归一、平移不变的片函数 \(h\)，记 \(P_h\) 为投到它的正交投影。则
\[
\begin{aligned}
 R_h&=E_{\rho(dx)}\left[1-\left(\int h\sqrt{p_x}\right)^2\right]
 =1-\|Kh\|^2/Z=\min_{f\ge0}\|K-f\otimes h\|_{\rm HS}^2/Z,\\
 R_h-r&=\sum_{i>0}(w_0-w_i)|\langle h,\phi_i\rangle|^2\ge0,\\
 R_h-\alpha q&=\|(\Pi-P_h)_y\psi\|^2+(1-\alpha)q .
\end{aligned} \tag{2}
\]
这里 \(\phi_i\) 是热算子的本征基，最优 \(f=Kh\)。第一行逐个 x 做最小二乘，后两行分别由谱展开和正交分解得到。取 \(h=\sqrt\rho\) 时，核的对称性给
\(R_h=1-E_{x,x'\ {\rm iid}\ \rho}\int\sqrt{p_x p_{x'}}\)，正是原前缀和 C 所上界的整片损失。任取正的 \(S=f\otimes h\) 都可继续上估，定标误差恰为 \(\|f-Kh\|^2/Z\)。最优真空片达到 \(r\)。若 \(\mathcal B\) 是平移不变分量上为零、介于 \(0\) 与 \(I-\Pi\) 间的动量乘子，式 (2) 末行将非平凡分量的权改成 \(I-\mathcal B\) 即可。

## 2. 一对端片，两条条件独立的半臂

在相同端片上令 \(W(B)>0,V(B)>0\) 是同一内部坐标 B 上两种臂权，积分为 \(K,S\)。可用 \(V=S R(B\mid x,y)\)，其中 R 为归一桥提议。原普通圆条件于两片后，两臂按 \(W/K\) 独立，第二臂先按反射统一方向。置 \(U_i=V(B_i)/W(B_i)\)，\(a=S/K\)，于是 \(E(U_i\mid x,y)=a\)。以下恒等式只需 \(S\) 对所用轨道不变。

对任何有界轨道得分 \(s\) 满足 \(\operatorname{diag}s\le\mathcal B\le I-\Pi\)，令
\[
 b=1-s>0,\quad k=\frac{b^{-1}}{\Pi b^{-1}},\qquad
 N=b-U_1-U_2+kU_1U_2. \tag{3}
\]
轨道上 \(\operatorname{diag} b\ge\Pi\)。对 \(b^{-1}\) 代入二次型，得 \(\Pi b^{-1}\le1\)，故 \(bk\ge1\) 且 \(\Pi k=1\)。于是
\[
 E(N\mid x,y)=k(a-1/k)^2+b-1/k\ge0,\qquad
 E N=\|K-S\|^2/Z-E_Js . \tag{4}
\]
第二式用 \(\int k S^2=\int S^2\)。通道得分可直接取[轨道角度式 (4)](../orbit-angle/ORBIT.md)中 \(a_d\) 对应的保护式。所有通道只做一次桥。若只用原得分 \(s=\gamma(1-\sigma),\ \sigma=(\Pi H)/H,\ 0\le\gamma\le1\)，也可选 \(k=1-\gamma+\gamma/\sigma\)，得到
\[
 N=(1-\gamma)(1-U_1)(1-U_2)+\gamma(\sigma-U_1)(\sigma-U_2)/\sigma . \tag{5}
\]
两种 k 都满足所需条件。取 \(\gamma=.329\)，\(E N\le c\) 足以进入原平移证明的三角形。仅条件均值有非负保证，实际交乘可为负。若两臂方差同为 \(v=a^2\chi^2(V/S\Vert W/K)\)，则
\[
 \operatorname{Var}(N\mid x,y)=2(ka-1)^2v+k^2v^2 .
\]
这是展开两个独立中心变量后的精确等式。

**有界的精确符号。** 可以另在联合权 \((W_1+V_1)(W_2+V_2)\) 下取样。读出
\[
 \frac{N-c}{(1+U_1)(1+U_2)} .
\]
其平均的符号等于原 \(E N-c\) 的符号，因为积分的分母恰相消。它是标签 \(00,01,10,11\) 四个数 \(b-c,-1,-1,k\) 的条件均值。正且倒数有界的 H 使其有界。此处需要联合律的平衡样本，普通圆上直接除以这个随机分母没有该等式。

**真实单缝的方差障碍。** 在三步臂中只删中央一步全部电耦合，保留时间键作为 Haar 变量，两侧磁权不动，得到正秩一 S。任何只依赖剩余场的整体再定标都不改变以下条件相对二矩。固定时间键之外的场，写该层电面半迹之和为 \(C_{\rm el}\)，\(Z_{\rm el}(t)=\int e^{t C_{\rm el}}\)。此时 \(U\) 正比于 \(e^{-\beta C_{\rm el}}\)，故
\[
 \frac{E(U^2\mid{\rm rest})}{E(U\mid{\rm rest})^2}
 =Z_{\rm el}(\beta)Z_{\rm el}(-\beta)
 \ge z(\beta)^{L^3},\qquad z(t)=2I_1(t)/t .
\]
事实上在偶周期立方格选一组完美匹配，仅以匹配边上的电面作指数倾斜。每对独立且各端的边缘是 Haar。未匹配边连接不同的对，半迹均值为零，Jensen 给每个因子下界 \(z(\beta)^{L^3/2}\)。再条件到端片用一次 Jensen，得 \(v\ge a^2[z(\beta)^{L^3}-1]\)。在本格 \(z(\beta)^{1728}>10^{450}\)。对式 (5)，若 \(E N\le c,\ \gamma=.329\)，则 \(\|K-S\|^2/Z\le c/(1-\gamma)\)。因此
\[
 \operatorname{Var}N\ge(1-\gamma)^2
 \left(1-\sqrt{c/(1-\gamma)}\right)^4 [z(\beta)^{1728}-1]^2>10^{899}.
\]
这里用到 \(E_Ja^4\ge(E_Ja^2)^2=\|S\|^4/Z^2\)。这条障碍针对留着原时间键的单层删耦合交乘。

## 3. 消去秩一片的定标，按动量给纯度计费

两独立普通圆的同侧臂核分别记为
\[
 F=K(x,y)K(x',y'),\qquad S=K(x,y')K(x',y).
\]
此节及以下使用这对 F、S 代替前面的 K、S，分母改为 \(Z^2\)。二者平方范数同为 \(Z^2\)，内积为 \(pZ^2\)，故 \(\|F-S\|^2/Z^2=2(1-p)\)。此处 S 不再要求秩一。同步平移 \(x,y'\) 保持 S，记其群平均为 \(\Pi_\times\)。若单圆各粗字符的热权为 \(\eta_\chi\)，则
\[
 Q_\times=\|(I-\Pi_\times)F\|^2/Z^2
 =1-\sum_\chi\eta_\chi^2\le2q-q^2 .
\]
两个因子的平移重叠是互为共轭的字符和，作群平均即得。于是式 (5) 可取 \(\gamma=.66\) 和同一双圆的 \(\sigma_\times\)。条件 \(2(1-p)-.66D_\times\le\tau\) 推出 \(r-.329q\le c\)，其中 \(D_\times=E[1-\sigma_\times]\le Q_\times\)。下面同时证明更一般的单圆计费法。

设 \(q_d\) 是[动量分类](../orbit-angle/ORBIT.md)中最小立方轨道重数 d 的非平凡粗频率总热权，\(Q=\sum_d q_d=q\)，每一个单态至多有 \(q_d/d\) 的热权。令
\[
 t_d=\frac c{1-a_d},\qquad
 \lambda_d^*=\min\left\{4-(2+2/d)t_d-\tau/t_d,\quad
                              2-(1+1/d)\tau\right\}.
\]

| d | 原三角形 \(a_d\) | 第一上限 | 第二上限 | 可用 \(\lambda_d\) |
|---:|---:|---:|---:|---:|
| 6 | .329 | 1.2909445 | 1.8572807 | 1.290 |
| 8 | .371 | 1.4504902 | 1.8623778 | 1.450 |
| 12 | .427 | 1.6609689 | 1.8674749 | 1.660 |
| 24 | .511 | 1.9712271 | 1.8725720 | 1.872 |
| 48 | .583 | 2.2300571 | 1.8751206 | 1.875 |

**命题。** 取末列系数，有
\[
 2(1-p)-\sum_d\lambda_d q_d\le\tau
 \ \Longrightarrow\ r-\sum_d a_d q_d\le c .                         \tag{6}
\]
实际得分 s 可把所有 \(\lambda_d\) 除以 1.875 后送入轨道保护式，再将得分乘回 1.875，得 \(E s\le\sum_d\lambda_d q_d\)。这项在原普通圆起点扣除。系数超过一时，不把该得分代入要求 \(bk\ge1\) 的式 (3)。

**证明。** 反设 \(r>R=c+\sum a_dq_d\)。写 \(A=\sum(1-a_d)q_d,\ B=\sum(1+1/d)q_d\)。热权集中给
\[
 p\le(1-r)^2+(r-Q)^2+\sum q_d^2/d,\quad
 p\le(1-Q)^2+\sum q_d^2/d,\quad p\le1-r\le1-Q .
\]

1. 若 \(A\le c\)，有 \(Q\le R\le\max t_d<.076\)。当 \(r<1/2\)，第一上端随 r 严格下降到 \(1/2\)，故可用 R 代入。所求左端下界是 q 向量的凹函数，只需检查原点和各 \(t_d e_d\)。原点给 \(\tau\)，其余由第一上限严格通过。若 \(r\ge1/2\)，则 \(2(1-p)\ge1\)，扣除至多 \(1.875\max t_d\) 仍严格通过。
2. 若 \(A\ge c,\ B\le1\)，用第二上端，所得下界仍凹。两超平面在正象限不交，区域顶点仅有各 \(t_de_d\) 和 \(d e_d/(d+1)\)。后者恰由第二上限控制。
3. 若 \(B\ge1\)，最后一个上端给 \(2(1-p)-\sum_d\lambda_d q_d\ge\sum_d(2-\lambda_d)q_d>\tau B\ge\tau\)。

三处都与前提矛盾。只保留全体重数下界 6 时可取 \(\lambda=1.290\)。若将扣项改成 \(.66(2q-q^2)\)，上述单变量证明在两段仍然凹，在 \(q=t_6\) 的余量为 \(0.00009444916\)，在 \(q=1\) 直接用 \(2(1-p)\ge4q-7q^2/3\) 也足够，\(r\ge1/2\) 时用 \(1-.66>\tau\)。这就证明双圆版本。

两上限是这种抽象谱蕴含的逐坐标上确界。取一真空及 d 个等权激发，总激发热权从上方趋于 \(t_d\)，或从下方趋于 \(d/(d+1)\)，分别逼近两上限。任何一个系数严格超过对应较小值，便有反例。这里没有断言这两列极端热谱均由 Wilson 格实现。

## 4. 用普通圆起点给出有界、保守的换接读数

两臂分别各有直连或交叉两种标签，权为 \(W_i,V_i\)，在四锚下积分为 F、S。四种联合标签未归一质量为 \(Z^2(1,p,p,1)\)。同标签 E 是两普通圆，异标签 O 是一个倍圆。以 \(P\) 表示包含内部场的平衡联合律，\(\pi=P(O)=p/(1+p)\)。只抽 \(P(\cdot\mid E)\) 即可，等概率选择 \(00,11\)，后者由前者重标。测 s 时先还原到标准两普通圆。

任选保持 P 的 Markov 更新 R，作 \(M=R^*R\) 或任何保持 P 的自伴非负更新。若 \(J_1\) 是终点 O 的指示数，\(j=E[J_1\mid E\ {\rm 起步}]\)，则
\[
 j=\pi-\frac{\langle1_O-\pi,M(1_O-\pi)\rangle_P}{1-\pi}\le\pi,\quad
 2(1-p)\le \frac{2(1-2j)}{1-j}\le4(1-2j).
\]
第一式代入 \(1_E=1-1_O\) 展开。中间函数递减且凹，最后是它在 \(1/2\) 的切线。可事先在任一固定 \(j_*\in[0,1/2]\) 取更合用的切线 \(2(1-2j_*)/(1-j_*)-2(j-j_*)/(1-j_*)^2\)。保守误差由上式的平稳协方差控制。有限次中间更新无需达平衡。将起点评分与末态指示合在一次平均中，代入 (6) 即得 (1)。

仅做一次条件标签热浴时，\(M\) 是正交投影，且
\[
 1-2j=E_E\left[\frac{1-U_1}{1+U_1}\frac{1-U_2}{1+U_2}\right].
\]
这一特例受直接换缝的面积障碍。要提高 j，可将中间路径加入状态空间或运输场。必须验证更新保持所用 P，且全过程满足上面的正性条件。

## 5. 分段换接的另一种有界读法

给定四锚，每臂取正权序列 \(W_0=W,\ldots,W_n=V\)。从直连真桥开始，逐步乘 \(W_j(B_{j-1})/W_{j-1}(B_{j-1})\)，除最后一步外各乘完后用保持该窗条件律的更新得到 \(B_j\)。乘积记 U。逐窗消去旧权得 \(E(U\mid{\rm 锚})=S/F\)。以各窗更新的平稳反向核倒走，反向路径律相对正向的密度为 \(U/(S/F)\)。这两句都由相邻未归一权相消得到。每臂使用独立随机数。

连同锚分布，正向完整律 \(P_+\) 从直连普通双圆起步，反向 \(P_-\) 从交叉重标的普通双圆起步。两者密度比为 \(Y=U_1U_2\)，因为锚密度比是 \((S/F)^2\)。等混合抽方向，反向数据放回正向坐标，则式 (5) 给
\[
 E_{\rm mix}\frac{2N}{1+Y}=2(1-p)-\gamma D_\times,\qquad
 N=b-U_1-U_2+kY .
\]
上述量有上界、未必有下界。取固定 \(M_0\ge0\)，将读数从下截到 \(-M_0\) 得到保守上界。它逐点不超过
\[
 \frac{2(b-2\sqrt Y+kY)}{1+Y}\in[0,2\max(b,k)] .
\]
后一个非负读数的平均上偏恰为 \(E_{P_+}(\sqrt{U_1}-\sqrt{U_2})^2\)。这是比较两臂路径质量的可测障碍。若要使用五通道高系数，在此节令 \(\gamma=0\)，再从对应普通圆起点单独扣 s，仍在同一次读数内平均。没有假设各中间窗已经独立平衡。

## 6. 现有读数能查到哪里

用[原链表](../axis-orbit/chains.csv)的单圆得分 \(d_i=1-(\Pi H_i)/H_i\)。取第一副本在数据中交换 x、y 的命名，由 J 对称仍是真普通双圆。令 \(H_\times=\sqrt{H_1(y,x)H_2(x',y')}\)。群上 Cauchy 给
\[
 1-\sigma_\times\ge d_\square
 =1-\sqrt{(1-d_1)(1-d_2)}
 =\frac{d_1+d_2}2+\frac{(\sqrt{1-d_1}-\sqrt{1-d_2})^2}2 .
\]
因此仅有单圆平均得分也能构造合法的双圆扣项。按链号 \((0,1),(2,3),\ldots,(30,31)\) 事后固定配对，各自使用相同帧和同一槽。每帧两个槽共享外场，只作平均。下表的标准误和单侧 95% 工作下端按 16 个链对计算。

| 读数 | 均值 | 标准误 | 工作下端 |
|---|---:|---:|---:|
| \((d_1+d_2)/2\) | .004611839 | .000439425 | .003841504 |
| \(d_\square\) | .006462201 | .000439232 | .005692205 |
| 同对增量 | .001850362 | .000021123 | .001813333 |

双圆读数本身变大，计入系数后，\(.66\,\bar d_\square=.00426505\) 仍低于 \(1.290\,\bar d=.00594927\)。在现有存档上优先选后者。两者均为回溯比较。此表无换接、无双臂交乘，不能把这一端和另一次实验的纯度或前缀上端直接拼成 (1)。若新实验验证 (1)，由[原三角形和扩盒](../axis-orbit/PROOF.md)才可推出同一裸耦合所有 \(L\ge512\) 的 \(a_{\rm lat}\Delta_L>.0026358\)。连续极限仍需另有统一输入。

### 最小复算

在仓库根目录运行下段。有理二态例只验读数恒等式，不用于立方重数。其 \(K\) 对角 3、非对角 1，桥相对噪声取 \(1/4,9/4\)，均值一。精确净值、从零下截的上界、非负上界依次为 \(.4288,.685183984375,.74755\)。

~~~bash
python3 -B - <<'PY'
from fractions import Fraction as F
from itertools import product
import numpy as np
from scipy.stats import t
c,alpha,beta=F(3158,100000),F(329,1000),F(66,100)
tau=4*c*(1-c)
q0=c/(1-alpha)
assert 4*q0-7*q0*q0/3-beta*(2*q0-q0*q0)>tau
assert 4*q0-7*q0*q0/3-F(129,100)*q0>tau
assert 1-beta>tau and F(5,3)-F(129,100)>tau
print("threshold, two margins",float(tau),float(4*q0-7*q0*q0/3-beta*(2*q0-q0*q0)-tau),float(4*q0-7*q0*q0/3-F(129,100)*q0-tau))
for d,a,l in zip([6,8,12,24,48],[329,371,427,511,583],[1290,1450,1660,1872,1875]):
    t0=c/(1-F(a,1000))
    m0=4-(2+F(2,d))*t0-tau/t0
    m1=2-(1+F(1,d))*tau
    assert F(l,1000)<min(m0,m1)<F(l+1,1000)
    assert t0<F(1,10) and F(l,1000)*t0<1-tau
    print(d,float(m0),float(m1))
# Two-state algebraic check, separate from the cubic orbit multiplicity.
K=lambda x,y:3 if x==y else 1
noise=((F(1,4),F(5,8)),(F(9,4),F(3,8)))
ex=net=den=pos=sgn=clp=square=single=F(0)
for x,y,a,b in product(range(2),repeat=4):
    z=K(x,y)*K(a,b)
    w=K(x,b)*K(a,y)
    d=F(z*z,400)
    sigma=F(z+K(1-x,y)*K(a,1-b),2*z)
    ex+=d*(1-sigma)
    net+=d*(1-F(w,z))**2
    for (i,h),(j,k) in product(noise,repeat=2):
        u,v=F(w,z)*i,F(w,z)*j
        r=(1-beta)*(1-u)*(1-v)+beta*(sigma-u)*(sigma-v)/sigma
        weight=d*h*k
        den+=weight*(1+u)*(1+v)
        sgn+=weight*(r-tau)
        A=F(w,z)*(F(1,2) if i==F(1,4) else F(3,2))*(F(1,2) if j==F(1,4) else F(3,2))
        pos+=weight*(r+u+v-2*A)
        clp+=weight*max(0,r)
        single+=weight*u
        square+=weight*u*v
p=F(17,25)
assert ex==F(8,25) and single==p and square==1
assert den==2*(1+p) and net==2*(1-p)
assert sgn==net-beta*ex-tau
assert pos==net-beta*ex+2*p*(1-F(7,8)**2)
assert net-beta*ex<=clp<=pos
print("clean, clipped, positive, sign",float(net-beta*ex),float(clp),float(pos),float(sgn/den))
B=F(2299188,10**6)
C=h=F(1)
for n in range(1,17):
    h*=B**2/(4*n*(n+1))
    C+=h
assert C**1728>10**450
A=np.loadtxt("math_tools/handoffs/2026-12-03/axis-orbit/chains.csv",delimiter=",").reshape(32,384,6)
assert (A[:,:,0]==np.arange(32)[:,None]).all() and (A[:,:,1]==np.arange(384)).all()
D=A[:,:,2:4]
d0,d1=D[::2],D[1::2]
g=(d0+d1)/2
z=1-np.sqrt((1-d0)*(1-d1))
assert np.min(z-g)>-1e-14
for label,a in [("single",D),("pairs",g),("joint",z),("gain",z-g)]:
    v=a.mean(axis=(1,2))
    se=v.std(ddof=1)/np.sqrt(len(v))
    print(label,v.mean(),se,v.mean()-t.ppf(.95,len(v)-1)*se)
print("second moment",np.mean(D**2))
PY
~~~
