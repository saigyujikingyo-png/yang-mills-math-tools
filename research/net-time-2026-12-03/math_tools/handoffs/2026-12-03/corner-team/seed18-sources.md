# 在普通 Wilson 无限格上同时取得轴向与斜向反射

四维各向同性 SU(2) Wilson，面权为 \(e^{\beta p}\)，p 为基本表示半迹。本文把[双向质量界](../tilted-spectrum/ANNULUS.md)所需的反射和谱展开接到原作用。使用同一对坐标 t,x，另两向记为 y,z。

* **指定时间柱，已证强耦合段。** \(0<\beta\le 3/5\) 时，在每个空间立方先取时间真空，沿偶边长扩盒。任一局部聚点都有 t,x 换轴、普通轴站点及键反射正性、两条斜轴站点反射正性。允许所有有界局域规范不变词。证明用原无源短圆和同空间的半周期平移，不需无限体积 Gibbs 态唯一。达到[同一扩盒种子](../adaptive-seed/GROWTH.md)的其他固定耦合也适用。
* **任意有限 \(\beta\ge0\)，存在一个原作用态。** 有一个平移不变的 Wilson Gibbs 态，轴向有完整反射正性（限 t,x 两轴），两斜向有所有 yz 切向词的**联合二点**反射正性。一张表即可容纳任意多个次数、任意 y,z 平移、同一 \((t,x)\) 上的有限乘积，特别包含 \(p_{yz},\ d_y p_{yz},\ F_j,H_j\)。这里选态时使用的辅助作用已在极限中去掉。未证明它等于预先指定的无扰动时间柱极限。
* **指定时间柱的另一条充分条件。** 只要一个明确的辅助二次作用的右压力斜率由该态达到，轴交换平均后就有同样的斜向二点正性。所得**谱支撑**再传回未平均的时间柱。第 4 节给出只看原律上尾的等价验收。
* **原连续族。** 第 5 节的四份原场读数允许处理细化时上确界发散的代表。固定耦合的选态定理没有交换十月构造的两重极限。本文没有给出指定弱裸耦合序列的物理质量隙。

## 1　同一空间上把斜环读成普通转移

先看偶数边长 L 的空间立方，取 \(A=L/2\)。令斜环在 t,x 平面的整周期由 \((A,A),(A,-A)\) 生成，y,z 仍长 L。以 \(d=t+\sigma x\), \(k=t-\sigma x\), \(\sigma=\pm1\) 记层，坐标 d,k 各模 \(2A\)，并且同奇偶。关于 \(d=0\) 的反射 \(\theta(t,x)=(-\sigma x,-\sigma t)\) 固定两张墙 \(d=0,A\) 上的每个点。

切向 y,z 链接在墙上固定。横跨两开半侧的作用面只有 tx 面，它的两条二步路径 u,v 按相同端点次序读为单位四元数。用一份标准四维高斯 \(d\gamma\)，有
\[
 e^{\beta u\cdot v}=\int
 e^{\sqrt\beta\,g\cdot u-\beta/2}
 e^{\sqrt\beta\,g\cdot v-\beta/2}\,d\gamma(g).
\]
逐面引入独立 g，墙内权均分，两臂条件独立且反射等律，反射 Gram 为条件平方。这里固定数据包括 g。只给原切向链接时不能丢弃这些横跨面。局部切分对照 [Kazakov–Zheng §3.2，式 (3.9)–(3.13)](https://arxiv.org/pdf/2404.16925#page=20) 和[本项目的半周缝](../odd-seam/SEAM.md)。

同一斜环也由 \((A,A),(0,L)\) 生成，按 t 读是原空间 \(L^3\) 上 A 步加 \(J=U_x^A\)。设 T 为最大本征值归一到 1 的普通真空转移，\(\Pi\) 为唯一真空投影，\(u_s=\operatorname{Tr}(I-\Pi)T^s\)。J 为酉对合，和 T 对易，\(J\Pi=\Pi\)。将固定局域读数装入宽 w 的带核 W，按同一真空值归一，放到接缝之外。若原读数上确界为 K，逐构型有 \(|W(z,z')|\le K T^w(z,z')\)，故 \(\|W\|\le K\)。空白缓冲可纳入 w。两种读数之差满足
\[
 \left|\frac{\operatorname{Tr}JT^{A-w}W}{\operatorname{Tr}JT^A}
                 -\operatorname{Tr}\Pi W\right|
 \le K\frac{u_{A-w}+u_A}{1-u_A},\qquad u_A<1 .                 \tag{1}
\]
分子按 \(\Pi,I-\Pi\) 拆开，用迹范数即可。原普通 \(L^4\) 周期取 \(J=I,A=L\)，分母可直接用 1。于是只要 \(u_{L/2-w}\to0\) 对每个固定 w 成立，任意局部表在原时间柱、普通立方与上述斜环有相同聚点。普通轴站点与键反射从原立方传入，斜向站点反射从斜环传入。全部角度只涉及整格置换与反向边。这里并未在原立方上把对角远墙当作逐点固定。

### 把已有的热尾送到更短的圆

[变长扩盒证明](../adaptive-seed/GROWTH.md)在 \(0<\beta\le3/5\)、\(M\ge256\) 给 \(M^3\) 上 \(n=\lfloor(25M+22)/44\rfloor\) 的 \(u_n(M)\le e^{-g n}\)，可取 \(g=0.03017\)。具体用的是该证明对 \(x=y n/M\) 的赔率界，单独知道全谱隙不会自动给出热尾。

保留时间长度 n 和 M，令 \(s=M/n\)，\(Q=Z(M)/Z(n)^s\)。同一耦合，把一根尚为 M 的空间轴延至 L，\(b=L/M\ge1\)。沿该空间轴读，短时间几何的转移记 D，长时间记 E。轴交换给 \(\operatorname{Tr}E^n=\operatorname{Tr}D^M\)。记 \(E^n,D^M\) 各自归一后的谱为 \(w_i,z_i\)。无论其余两轴多长，
\[
 Q=\sum_i w_i^s,\qquad Q'=\frac{\sum_i w_i^{sb}}{(\sum_i z_i^b)^s}
 \ge Q^{(L-n)/(M-n)}.
\]
末步用权 \(w_i\) 对 \(w_i^{s-1}\) 作 Jensen。三根轴都延长后，\(Q_{L^3}\le(1+u_n(L))^{-(s-1)}\)，初值 \(Q_{M^3}\ge(1+u_n(M))^{-s}\)，故
\[
 \boxed{\quad u_n(L)\le(1+e^{-g n})^{\,M(L-n)^3/(M-n)^4}-1 .\quad}       \tag{2}
\]
取 \(M=\lfloor44(L/2-w-1)/25\rfloor\)，则 \(n\le L/2-w\)，\(n/L\to1/2\)，指数趋 \(44\cdot25^3/19^4<6\)。所以 (1) 的误差有指数率下端 \(g/2\)。同法对任意固定 \(0<c<25/44\) 可取 \(M\sim44cL/25\)，把热尾送至 \(\lfloor c L\rfloor\)，只需向下取整确保 \(n\le\lfloor cL\rfloor\)。若不同轴延至 \(L_i\ge M\)，立方幂换成三个因子之积。

该估计还允许奇数空间边长。先将时间柱与普通 \(L^4\) 比较，再沿 x 用同一个 \(L^3\) 截面比较 x 周期 L 与 \(L+1\)，二者均贴近 x 真空。最后在 \((L+1)\times L\times L\) 的空间上按 t 比较原 L 步和 \((L+1)/2\) 步加半扭，套用三个不同长度的版本。奇数普通圆只用于热迹比较。需要无限格的普通轴反射时也可从原时间柱的时间反射及极限换轴取得。普通等边四维环在所有坐标置换下不变，所以在**同一个**聚点中，每对坐标都可采用上述斜反射。若从连续柱函数推广到有界可测局域词，在固定聚点的有限边边缘上作连续函数的平方均值逼近并取顶点规变平均即可。

## 2　任意耦合下选择同一个态，容纳全部切向词

本节迁移 [Qiu，arXiv:2611.35889v1，附录 A](https://arxiv.org/pdf/2611.35889v1#page=23) 的压力比较。原文的模型为三维球面自旋，证明选出一个态。作者 [Lean 固定版](https://github.com/whyihaveyou/rp-rotation-lean/blob/371626b2359e5b23be0e87f1473fa389364db8a7/MathlibProbe/RotorONAllNRotation.lean#L56-L86) 的格点是三维。以下给四维 Wilson 的推导，直接变各核的系数，允许矩阵交叉项，不调用原文的非负两点或旋转极限定理。

令 \(r=(t,x), b_\perp=(y,z)\)。取一列实连续局域规范不变函数 h，只用某一 \((t,x)\) 的 y,z 切向链接。各有限支撑取可数一致稠密族，含有理线性组合并按需归一到 \(\|h\|_\infty\le1\)。记 \(h_{r,b_\perp}\) 为其平移。对平面核 C 写
\[
 {\cal I}(C,h)=\frac12\sum_{r,b_\perp}\sum_{v\in\mathbb Z^2}
             C(v)h_{r,b_\perp}h_{r+v,b_\perp}.
\]
有限环上所有坐标按周期读，保留核的全部周期像。每点均值记 \(e_\mu({\cal I})\)，即只保留锚点为零的求和。

取参数域 \(0<b<a,\ 2a+b<1\) 中的稠密有理点，记
\[
 \widehat C_{a,b}(p,q)=
     [1-a(\cos p+\cos q)-b\cos p\cos q]^{-1} .                   \tag{3}
\]
枚举所有核和词的配对为 \((C_j,h_j)\)。若 h 的支撑半径为 R，链接数为 l，可取
\[
 \mathcal J=\sum_{j\ge1}\alpha_j\mathcal I(C_j,h_j),\qquad
 \alpha_j=\frac{2^{-j}}{(1+R_j+l_j)\sum_v(1+|v|_1) C_j(v)} .
\]
核是步权 \(a/2\)（每个轴邻点）与 \(b/4\)（每个角邻点）的 Neumann 和，总单步质量 \(2a+b<1\)。故逐项非负且有有限一阶矩。上述系数使每点作用、每条边所涉作用及切开大盒时的界面费用都绝对可控。

**辅助作用的反射。** 在普通偶方环或第 1 节的斜环上，C 的周期化恰为精度 \(I-A\) 的高斯协方差，A 为上述对称步核。对每个横向锚点另用一份实高斯场，线性项 \(\sqrt{\gamma}\sum_r h_{r,b_\perp}\phi_r\) 积掉即给 \(\gamma\mathcal I(C,h)\)。各系数 \(\gamma\ge0\) 时，

1. 普通轴站点反射没有直接跨越两开侧的高斯步。轴键反射跨界矩阵的切向乘子为 \((a+b\cos q)/2>0\)。
2. 斜轴站点反射跨越两开侧的步只有 \(\pm(1,\sigma)\)，反射后的矩阵为 \((b/4)I\)。两张墙逐点固定。
3. 高斯跨界正矩阵给出非负平方分解，或再引入实高斯把跨界项线性化。固定墙上的 \(h\phi\) 只读墙，其余各项在单侧。Wilson 斜面用第 1 节。普通轴键反射时在两道界面把法向跨边设为单位元，可在给定这些边后对另一侧端点作顶点规变，Haar 及规范不变插入不变。跨面权随即为 \(e^{\beta u\cdot v}\)。全过程只需原轴键反射两闭顶点半侧内的规范不变词。

先取有限个高斯场，积分后在有限格上一致取极限即可。固定 \(s>0\)，基本 Wilson 指数加 \(s\mathcal J\) 后，普通方环有轴向正性，斜环有斜向正性。两类等边有限环都保持 t,x 的有符号置换群 \(D_4\)。

**可用方向的稠密性。** (3) 的实线性张成在 \(D_4\) 不变的实连续平面频率函数中一致稠密。若有限实测度消去所有核，令 \(X=\cos p+\cos q, Y=\cos p\cos q\)。其对 \((1-aX-bY)^{-1}\) 的积分在 \(2|a|+|b|<1\) 实解析，在开参数域为零，故原点各 Taylor 系数给出全部 \(X^iY^j\) 矩为零。X,Y 决定两个余弦的无序对，分离群轨道。多项式稠密和对偶性得证。

取任一斜向站点 Gram 测试
\[
 Q_\mu=\sum_{i,j} c_ic_j\,E_\mu[h_i(\theta r_i)h_j(r_j)],
 \qquad d(r_i)\ge0,
\]
位置中的横向偏移吸收入各 h。先取实系数，复数由两组实系数恢复。对 \(D_4\) 不变态，位移可作群平均，互换两个标签也不改变二点，因为群含反向。对每个交叉项用 \(h_i+h_j,h_i,h_j\) 极化，再对每项的位移余弦群平均用 (3) 一致逼近。标签的归一倍数可吸收到系数中，非稠密表内的连续标签最后用一致逼近。每个实 h 的平移自配对是质量至多 \(\|h\|_\infty^2\) 的正 Fourier 测度。因此对任意 \(\varepsilon>0\) 有一个**有限**实组合 \(\mathcal H=\sum_j b_j\mathcal I(C_j,h_j)\) 满足
\[
 |e_\mu(\mathcal H)+Q_\mu|\le\varepsilon                          \tag{4}
\]
对所有平移及 \(D_4\) 不变态同时成立，包括周期延拓态。取足够小但固定的 \(c>0\) 使 \(\alpha_j+c b_j\ge0\) 对全表成立。这是给定测试和精度的选择，无需对所有测试共用 c。

## 3　只比较有限配分就能完成选态

写 \(p_U(K)\) 为有限周期 U 上 Wilson 指数加总作用 K 的对数配分除体积，Haar 归一。对 \(K=s\mathcal J\) 或 \(s(\mathcal J+c\mathcal H)\)，\(0\le s\le1\)，普通矩形及上述斜环的每点压力都有同一极限 \(p(K)\)，误差 \(O(1/\ell)\)，其中 \(\ell\) 为最短边的量级。简证是把两种基本域分别铺成共同更大整周期的格，链接变量按正向起点归属。比较各小块独立闭合与大格统一闭合。有限作用项只有支撑碰到分界才会变化，其锚点比例至多 \(C(1+R+|v|_1)/\ell\)，斜环的两种层坐标也给此上界。逐项用两倍上确界求和，得到指数差的逐构型界，取对数配分后仍成立。两种周期格有共同整倍周期，比较常数与大格倍数无关。对角环的坐标体积按实际点数计。

固定 \(s>0\)，取加 \(s\mathcal J\) 的普通方环热力聚点 \(\mu_s\)。用 U 表示这组普通环，V 表示独立增长的斜环。凸性给
\[
 sc\,e_{U,s\mathcal J}(\mathcal H)
 \le p_U(s\mathcal J+sc\mathcal H)-p_U(s\mathcal J)
 \le sc\, e_{V,s\mathcal J+sc\mathcal H}(\mathcal H)+O(1/\ell).
\]
V 上斜向正性与 (4) 使最后的每点均值至多 \(\varepsilon\)。先放大两环，得 \(Q_{\mu_s}\ge-2\varepsilon\)。令精度任意，故同一 \(\mu_s\) 对所有所需二点测试成立。\(s\downarrow0\) 后再取一局部聚点 \(\mu_*\)。对任意固定有限边集，附加指数中涉及它的部分一致为 \(O(s)\)。局部条件律趋于普通 Wilson 条件律，故 \(\mu_*\) 为原作用 Gibbs 态。轴向正性、两条斜轴二点正性、平移和 \(D_4\) 不变性都保留。也可直接在偶立方取 \(s_L=L^{-1/2}\)，上式除以 \(s_Lc\) 后误差仍趋零。

### 两个斜层共享同一正谱

在 \(d\ge0\) 上的切向词线性张成中，取 \(\langle f,g\rangle_0=E[\overline{\theta f}g]\) 的反射商。设 \(n=(1,\sigma),\ k=(1,-\sigma),\ a_0=(1,0)\)，令 \(V=\tau_n, U=\tau_k, W=\tau_{a_0}\)。V 对称，
\(\langle f,Vf\rangle_0=\langle Vf,Vf\rangle_{d=1}\ge0\)。
反复使用 \(\|V^m f\|_0^2\le\|f\|_0\|V^{2m}f\|_0\)，且所有项受普通 \(L^2\) 范数控制，故 V 降到商上为正收缩。U 酉。平移和反射给
\[
 W^*=\tau_{(0,\sigma)},\quad W^*W=WW^*=V,\quad W^2=VU .
\]
先在半侧词上核验两个伴随的配对，利用 \(\|W f\|_0^2=\langle f,Vf\rangle_0\) 及另一方向同式降到商上。因此对每个切向词 h，其二点 \(G(r)=E[\bar h(0)h(r)]\) 有共同正谱 \(d\nu(\lambda,u,w)\)，满足
\[
 G(mn+jk)=\int \lambda^m u^j\,d\nu,\qquad
 G(a_0+mn+jk)=\int w\lambda^m u^j\,d\nu,                          \tag{5}
\]
其中 \(m\ge0, j\in\mathbb Z, |u|=1, |w|^2=\lambda\in[0,1], w^2=\lambda u\)。奇层在 \(\lambda=0\) 自动消失，含两种平方根分支，不需选全局连续的半角。不同词的交叉谱由极化或谱 Cauchy 给有限总变差。该结论只对上述二点空间使用斜反射。第 1 节的全局域正性另允许把任一有限厚度块移至半侧后再读。

## 4　预先指定态的一个标量验收

现在令 U 为无扰动普通矩形，最短边 \(\ell\to\infty\)，局部极限 \(\mu\)。这包括有限空间先取时间真空后再扩盒的聚点，按可数稠密表选充分长时间周期即可。记 \(p(s)=p(s\mathcal J)\)，\(P_{U,s}\) 为相应有限律。所需单个标量条件为
\[
                       e_\mu(\mathcal J)=p'_+(0).                    \tag{6}
\]
若压力在零点沿该方向可微，此条件自动成立。一般情形下右边是上端。设 \(\bar\mu\) 为 \(\mu\) 的 \(D_4\) 平均。由于 \(\mathcal J,\mathcal H\) 不变，有限矩形虽不必换轴，其两项每点均值可在群平均后读取。把第 3 节第一个凸性比较改在无扰动端点，
\[
 sc\, e_{U,0}(\mathcal H)
 \le sc\varepsilon+
 p_U(s\mathcal J)-p_U(0)-s e_{U,0}(\mathcal J)+O(1/\ell).
\]
固定测试和精度，先扩盒再令 s 趋零。由 (6) 和 (4) 得 \(Q_{\bar\mu}\ge0\)。原矩形在 t,x 轴的正性同时保留。若[谱支撑结论](../tilted-spectrum/ANNULUS.md)在 \(\bar\mu\) 上成立，则对每个切向词，该态普通 t 的联合转移谱是八个非负谱的平均。这由所有 \(T^mU_x^j\) 矩及紧集上唯一性给出。因此每一原分量的谱都受八倍平均谱支配。应用到未中心化谱，或先对所有分量作相同空间差，避免把分量均值与总均值混淆。若逐态去均值，新增的均值离散度只在 \((E,p)=(0,0)\)。

(6) 有两个原律复核方式。对于任意 \(s_\ell\downarrow0,\ \ell s_\ell\to\infty\)，
\[
 \frac{D_{\rm KL}(P_{U,0}\Vert P_{U,s_\ell})}{s_\ell|U|}
 =\frac{p_U(s_\ell\mathcal J)-p_U(0)}{s_\ell}-e_{U,0}(\mathcal J)
 \longrightarrow p'_+(0)-e_\mu(\mathcal J).                         \tag{7}
\]
亦等价于对每个 \(\eta>0\)，原律下
\[
 \limsup_U |U|^{-1}\log P_{U,0}\{\mathcal J/|U|>e_\mu(\mathcal J)+\eta\}<0 .
\]
正向用固定小 s 作 Chernoff。反向将原指数矩按这个事件拆开，利用 \(\mathcal J/|U|\) 的一致有界性，先取 s 小于上尾指数除以足够大的界，再取每点对数极限。这个条件只控制一侧。未对所有裸耦合证明 (6)。

## 5　如何对照十月构造的真实连续族

令 \(N=P/a\) 为原立方格边数。原作 [side_four](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L67-L76) 保证四整除。对固定分离局域词 W，带宽 w 包住所有微观支架及缓冲，\(aw=O(1)\)。取 P 足够大使 \(w<N/4\)，使用**原盒和原耦合的代表**，在计算斜环时只把同一局部函数搬到无缝位置。记
\[
 B=T^{(N/4-w)/2}WT^{(N/4-w)/2},\qquad
 \|B\|_4^4=\operatorname{Tr}(B^*B)^2\le C_W Z_N .                  \tag{8}
\]
最后一式来自普通原立方上四份相隔 \(N/4\) 的 W 或其反射伴随。实幂只作两边均分，拼接后的空段为整数。每份词内真实分离，四份之间有统一正物理余量，故可用[逐配置反射](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L17-L19)与[全周期固定分离界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)。无须给原代表的普通同点平方统一上端。

将 (1) 的激发行换成 Schatten Hölder，
\[
 |\operatorname{Tr}(I-\Pi)JT^{N/4} B|\le u_{N/3}^{3/4}\|B\|_4,
 \quad
 |\langle W\rangle_{\rm diamond}-\operatorname{Tr}\Pi W|
 \le\frac{u_{N/3}^{3/4}+u_{N/2}}{1-u_{N/2}}\|B\|_4 .              \tag{9}
\]
普通原环则以 \(T^{3N/4}\) 取代 \(JT^{N/4}\)，上端为 \((u_N^{3/4}+u_N)\|B\|_4/Z_N\)。于是若沿原次序
\(\limsup_{P\to\infty}\limsup_{a\to0}u_{\lfloor N/3\rfloor}=0\)，固定物理分离矩在三种几何的差都趋零。这里 \(Z_N=1+u_N\)。固定耦合公式 (2) 不提供弱裸耦合轨迹的这项一致输入。对照原文的[逐周期点核](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Profiles.lean#L25-L46)，先固定物理布局和有限标签，先细化、再沿给定提取扩盒，最后才增加词表或时间。

原连续表本身获得斜面反射还有更短的依据。把任一严格置于正半空间的分离词连位置和**商标签**整体转到正时间侧，用[反序共轭的词反射](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Words.lean#L56-L70)、[轴正性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Words.lean#L119-L124)、[商旋转的群律、实结构与协变](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Stress.lean#L28-L52)。[每个字符继承同一作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L136-L145)，[整词平均和满支撑](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L78-L117)及[逐相重建、谱锥和真空唯一性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L66-L81)均在同一固定版。由此只得到反射 Gram，不能凭连续旋转断言物理空间中的某张原微观切片与任意斜面条件信息相同。[真实半空间切口](../../../../scalar/physical_field_buffer.md)在有限立方上固定两张完整的切向链接墙，空间墙包括时间链接。斜墙的高斯变量也不可省。

[共转源](seed10-explore.md)使用[逐相稠密词表](../../../../scalar/local_word_density.md)、[正能空间动量的零平面](../../../../scalar/phase_ir_transfer.md)与小的内部平移。固定正能开窗可用连续非负谱滤子见证，再由相连续性和满支撑传递。小但非零的混合权不能按此法给指定相小量。[固定次数面多项式](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/48a1dc2d41f83fe503d495a580c5d380107ce7f8/research/face-tower-2026-12-03/math_tools/handoffs/2026-12-03/face-tower/README.md#L3-L22)及[原一次面](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/91102da50b74060d5e30e3ce87d996a32f7b4658/research/casimir-plane-2026-12-03/math_tools/handoffs/2026-12-03/casimir-plane/README.md#L3-L17)的已付首段长度按格步计，空间面词二点也不自动覆盖重整化稠密表。第 2 节选出的态更没有自带原 y 轴电面估计。

## 6　独立反向检验与来源记录

[程序](seed18-sources.py)从项目根运行，仅需 Python 3 和 NumPy，不写文件。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/corner-team/seed18-sources.py
~~~

取 (3) 的 \(a=1/4,b=1/8\)。普通 \(8\times8\) 环，\(d=t+x\bmod 8\)。取严格内层 \(d=3\) 的两点 \((3,0),(7,4)\) 作差，关于 \(d=0\) 的反射平方为 \(2[C(3,3)-C(1,1)]=-0.170375687964\) 附近。程序用有理 Neumann 和到 60 阶，余项按行和 \(5/8\) 估计，严格区间宽小于 \(3.8\cdot10^{-12}\)，上端小于 \(-1/10\)。同一局部精度在斜适配环的两斜 Gram、普通环的两轴镜像类型上均通过，最小特征值的负误差不到 \(9\cdot10^{-16}\)。这反驳了省掉有限立方远缝平移的一般推理。它不是 Wilson 真空反例。

程序还用 (3) 的两个实根分支核对 (5)，奇偶矩最大误差 \(6.7\cdot10^{-16}\)。4096 个二态配置穷举的压力余项每点为 .005464220271，直接相对熵一致。100 组非自伴带核的 (9) 左右最大比 .23714650。对 \(w=0,600\le L\le10000\) 的所有偶 L 用有理数验算 (2) 的指数，最大值小于 5.449。这些是公式检查，不为实际裸轨迹估计 (6)、(7) 或 (9) 的热尾。

2026 年 12 月 3 日重读项目 48 小时缓存，`python3 -B math_tools/tool.py feeds` 输出 SHA256 为 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`，含 OpenAI math 3344da59、Anthropic formal-math 487d5598、DeepMind superhuman 9b620a92 与 AlphaProof Nexus 0647711a。定向新增的是 Qiu 附录 A 的选态方法。其[作者固定版镜像矩接口](https://github.com/whyihaveyou/rp-rotation-lean/blob/371626b2359e5b23be0e87f1473fa389364db8a7/MathlibProbe/ReflectedLatticePacket.lean#L11-L37)把有限表正性和极限平移不变性分别列作输入。本文复核了原文及这些声明，未运行该外部 Lean 工程，也未将本文 Wilson 迁移形式化。
