# 第 187 轮狄拉克　Wilson 复相位半圈的分扇区上端和中心扭转的局部读法

2026-12-18。式号 DCR。接[原式 (29)、(54)–(60)](../physical-stride168/INPUT.md)、[QT 的极慢支](../physical-quarter169/README.md)、[DY1–8](../physical-energy180/README.md)、[DMM1–6](../physical-moment185/README.md)、[DPL1–4、50–70](../physical-pulse186/README.md) 与 [SS1–9](../physical-sheet186/ORBITS.md)、[SS10–20](../physical-sheet186/JUMP.md)。本页各数均在原有限格上定义。

## 短报告

**对原 Wilson 作用，复相位不会把一个实热权很小的整扇区抬到一阶。** 令 \(U\) 为原来调平的一步，\(B_t\) 为同样调平、每个面按半圈份额标 \(e^{itY}\) 的真半圈核，\(\mathcal X=\operatorname{Tr} U^L\)。在任一空间动量和电角色的并 \(E\) 内，以 \(\lambda_j\) 记 \(U^L\) 的降序对数根，\(s_j\) 记 \(E B_t\) 的降序奇异值。对全部 \(j\) 同时有
\[
 \boxed{\quad
   \prod_{i\le j}s_i^2\le
   \exp\!\left(Cjt^2+\theta\sum_{i\le j}\lambda_i\right),\qquad
   \|E B_t\|_{\rm HS}^2\le e^{Ct^2}\sum_{i\in E} e^{\theta\lambda_i},
   \qquad \theta=1-C_0t^2/L^4\ge1/2 .
 \quad}
\]
这是原裸点实谱的上端。证明直接用单面电卷积中相邻 Bessel 系数比的复对数，先按表示收取二次费用，再取外幂。单独用核元取模的 DPL60 不能保留电角色。DCR22–24 把结果用在同一对端片上的三只核，保留公共分母。若 \(Q\) 为总作用猜原号的平方亏损，则任何固定频窗内，将三臂**同时**改为中心平均的相位差至多 \(C_\nu(Q+1/X)\)，其中已付归一。对全空间平移平均只需 \(C_\nu/X\)。

**可以只在一根原圆上读 \((x,W)\)，把补半用谱表算出。** 这里 \(x=\beta S/L^2\)，\(W\) 是两张完整对径片。即使不加平滑，DPL50 的积分也可用
\[
 |t|\le C_P\sqrt{\log M},\qquad
 r=M+O_P\big(M/(\log M)^{1/3}\big)
\]
逐频保留补半核的前 \(r\) 项，给 \(O_P(M^{-P})\) 绝对误差。全部频率还可共用只有 \(M^{o(1)}\) 个空间动量的名单。\(P>0\) 可任意预定。DCR25–34 通过条件密度的平方积分支付误差，没有把 \(L^2\) 长度乘回来。此处保留原 \((x,W)\) 的真律，未仅凭低热根算出这些复奇异向量。没有证明积分沿真实历史有固定正下端。

**一项反向约束。** 对同一张非零电缝，若 \(Q\to0\)，原归一的带缝和普通圆在任何留固定正空隙的时间段上总变差趋零，整圆作用的一切有界频率也难以分辨。可是只用一根绕满时间和一条空间轴、另外两向各宽 \(w\) 个顶点的管内**伴随边**，可辨认所穿的中心扭转，错质量至多 \(C L^2\exp[-(\beta-C\log\beta)w^2]\)。这一结论不需要 \(Q\) 小。第 7 节还把未平滑的 \(\mathcal I\) 归到两项局部伴随面预测的和，在同一原三半联合律下给显式误差。原普通圆上两端相对中心位也可读，省去 [TW13](../physical-twist151/README.md) 的额外基本表示询问，允许上述非零错率。不能据此宣称有真实反向比热上端、真七批下降或物理质量隙。

## 1　用哪一根圆

沿 [B1](../physical-bands140/README.md)、[EC1–4](../physical-echo174/SETUP.md) 与 DPL1–4 的普通 S1 同史无界支。保留原相和提取、完整 Gauss 迹、首根一份、全部动量、电通量、整数重数、共同四体积减法及真实整步短时热尾。先定有限物理前缀、几何、分母与精度，在充分晚参考外盒取相容细格，扩外盒后才增物理层。\(X\) 在空间 \(u_j(4,8,32),\ u_j=2^j u_0\) 的首根归零热表上读，工作圆为四边 \(16u_j\) 的普通方盒。明确写成
\[
 \begin{gathered}
 X=K_j(1)^2/K_j(2)\to\infty,\qquad
 X[K_j(1)K_j(3)/K_j(2)^2-1]=O(1),\\
 La_{\rm lat}=16u_j,\quad 8\mid L,\quad L\ge X^4,\quad V=L^4,
 \quad \beta\to\infty,\quad\beta=O(\log L),\quad M=X+O(1).
 \end{gathered}\tag{DCR1}
\]
正边独立概率 Haar 为底，\(SU(2)\) 单位四元数，反边取逆，实部是基本半迹。每张正面一次，\(S=\sum_p(1-\Re U_p)\)，\(d\rho=e^{-\beta S}dU/Z\)。按 DY2 每整步收跨片面全部及两端空间面各半，乘 \(\beta/L^2\)。记 \(W=(Z_{-L/4},Z_{L/4})\)，两半读数分别乘二为 \(U_1,U_2\)，同一 \(W\) 下独立补的真半圈同样乘二，记为 \(Y\)。单步传递 \(T(s)\) 用完整权 \(e^{-sS}\) 的上述分法，\(\xi_0\) 是 \(T(\beta)\) 首根，\(c\) 用 DY3。写
\[
 \begin{gathered}
 x=(U_1+U_2)/2,\quad U=e^{c/L}T(\beta)/\xi_0,\quad
 \mathcal X=\operatorname{Tr}U^L=X+O(1),\quad
 B_t=\big[e^{c/L}T(\beta(1-2it/L^2))/\xi_0\big]^{L/2},\\
 dP_W=B_0^2\,dW/\mathcal X,\quad
 a_t(W)=E[e^{itY}\mid W]=B_t(W)/B_0(W),\qquad |B_t|\le B_0 .
 \end{gathered}\tag{DCR2}
\]
\(dW\) 是两片积概率 Haar。实核严格正。与 DPL54 相比，各核同乘了一只正标量。所有复步仍在原点取共同调平因子。

原号 \(A\) 在 \(\pm L/8\) 两张切片上读，\(h=e_A\)，\(p_{\max}\le5/(4M)\)，\(Q=1-E\|E[h\mid x]\|^2\)。七批 \(K=Q_0Q_1Q_2Q_3Q_2Q_1Q_0\) 保单根六钉内积。仍用两份同参原场和预定中央色，逐对分别保两根六钉内积之和，算 \((K\otimes K)P_{\diamond,C}(K\otimes K)\) 的原序减换序。沿 DY7 有
\[
 C_h(n)=\langle h,K^n h\rangle-\|E[h\mid x]\|^2,\qquad
 0\le Q-C_h(n)\le C(1-\Gamma_n).
 \tag{DCR3}
\]
\(m_A\) 是 \(H_0=\beta^{-1}d_\rho^*d\) 平稳辅助扩散失配首次达到 \(1/4\) 的正整数。以下给 \(Q\) 的下端还须配 \(C_h(m_A)\) 上端才能在该时刻给下降。补半、投影及缝只用于算积分。

## 2　每个表示付自己的衰减

单个时间面在时间规下的卷积是 \(k_z(g)=\exp[-z(1-\Re g)]\)。在维数 \(n=1,2,\ldots\) 的表示上根为
\[
 F_n(z)=2e^{-z}I_n(z)/z,\qquad
 I_n(z)=\sum_{k\ge0}\frac{(z/2)^{2k+n}}{k!(n+k)!},\qquad
 r_j(z)=I_{j+1}(z)/I_j(z).
 \tag{DCR4}
\]
用 \((2/\pi)\sin^2 v\,dv\) 与 \(\sin(nv)/\sin v\) 的字符积分，或 [U5](../physical-uniform147/README.md) 的分部积分再作整函数延拓即可。以下不需 Bessel 关于复零点的外部结论。

### 2.1　右半平面里相邻比的界

由级数逐项相减和求导，
\[
 r_j=\big(2(j+1)/z+r_{j+1}\big)^{-1},\qquad
 r'_j=1-r_j^2-(2j+1)r_j/z .
 \tag{DCR5}
\]
在 \(\Re z>0\)，各 \(I_j(z)\) 非零，\(|\arg r_j(z)|\le|\arg z|\)。确实对固定 \(z\)，级数首项外的相对绝对和不超过 \(e^{|z|^2/(4(j+1))}-1\)，故充分大的阶非零且 \(r_j(z)\sim z/(2(j+1))\)。此时实部严格正。由第一式倒推，分母实部正，逐项得到非零。对任意 \(\varepsilon>0\) 使 \(|\arg z|+\varepsilon<\pi/2\)，高阶比在这个对称扇区内。加和与取倒数都保扇区，最后令 \(\varepsilon\downarrow0\)。

沿 \(z=s e^{i\phi}, |\phi|\le\pi/4\)，令 \(w=1-r_j(z),\ d=2j+1\)。由 DCR5，
\[
 \begin{aligned}
 w'+[e^{i\phi}(1+r_j)+d/s]w&=d/s,\\
 |w(s)|&\le d\int_0^1 v^{d-1}e^{-s(1-v)/\sqrt2}\,dv
                \le \min(1,\sqrt2 d/s).
 \end{aligned}\tag{DCR6}
\]
导数取实参数 \(s\)。积分因子在零端有 \(s^d\)，且 \(\Re(e^{i\phi}r_j)\ge0\)。

对圆盘 \(|z-\beta|\le\beta/2\) 取主值 \(\log r_j\)。写 \(b_j=\min(1,(j+1)/\beta)\)。若 \(b_j\le1/100\)，DCR6 给 \(|1-r_j|\le6 b_j\)，故 \(|\log r_j|\le12 b_j\)。其余情形用 \(|\Im\log r_j|\le\pi/4\)。合并得
\[
 \log r_j(\beta(1+v/2))=\sum_{l\ge0}c_l v^l,\qquad
 c_l\in\mathbb R,\quad |c_l|\le C b_j\quad(l\ge1).
 \tag{DCR7}
\]
确实单位圆上虚部的第 \(l\) 个正频系数是 \(c_l/(2i)\)，常项可以任意大。令 \(v=-2i\epsilon,\ |\epsilon|\le1/4\)，一次项纯虚，余项总模不超过 \(C b_j\epsilon^2\)。

对正实数 \(s\)，\(r_j(s)\) 是 \([-1,1]\) 上权 \(e^{su}(1-u^2)^{j-1/2}\) 的均值。将指数展开并逐项积分，或对 \(s^{-j}I_j(s)\) 的相应积分取对数导数即得。其导数是正方差。DCR5 给 \(r_j^2+(2j+1)r_j/\beta\le1\)，故
\[
 -\log r_j(\beta)\ge\operatorname{arsinh}((2j+1)/(2\beta))
                     \ge c_* b_j .
 \tag{DCR8}
\]
最后一步在零到一间用导数下端，在一以上用单调性。用 DCR7–8 对 \(j=1,\ldots,n-1\) 求和。平凡根用积分取模，得到对所有阶一致的单面比较
\[
 \boxed{\quad
 |F_n(\beta(1-i\epsilon))|\le F_1(\beta)
        \left(\frac{F_n(\beta)}{F_1(\beta)}\right)^{1-C_*\epsilon^2},
 \qquad |\epsilon|\le\epsilon_0,\quad C_*\epsilon_0^2\le1/2 .
 \quad}\tag{DCR9}
\]
缩小 \(\epsilon_0\) 到至多 \(1/4\)。这里不能把最后的幂直接改成一。固定 \(\beta,\epsilon\ne0\) 令 \(n\to\infty\)，级数首项给模比 \((1+\epsilon^2)^{(n-1)/2}(1+o(1))\)，无统一乘数。

## 3　真 Gauss 传递的外幂

片上空间边数 \(N=3L^3\)。令 \(A\) 暂记实磁半权乘子，\(D\) 为归一电卷积 \((k_\beta/F_1(\beta))^{\otimes N}\)。先在全部片上作用，再限制到 Gauss 空间。时间边 Haar 恰给点规投影，\(A,D\) 和下列电、磁因子分别与它对易。沿 [DY3](../physical-energy180/README.md)，置
\[
 q_0=\xi_0/F_1(\beta)^N,\qquad R=e^{c/L}/q_0,\qquad
 U=R A D A,\qquad 0<A\le1,\quad 0<D\le I .
 \tag{DCR10}
\]
\(U\) 的等式限在 Gauss 空间。\(0\le-\log q_0\le C N\)。上端的证明可先在未压缩空间对 \(ADA\) 试所有边离单位元弦距至多 \(\beta^{-1/2}\) 的箱指标。每根边的箱质量至少 \(c_1\beta^{-3/2}\)，\(F_1(\beta)\le C_1\beta^{-3/2}\) 由球角积分。箱中每张磁面及箱对之间每张电面只付有界指数，故 Rayleigh 商至少 \(e^{-CN}\)。未压缩正核的最大根有非负主向量，平均点规后非零，仍是同根。故上端也对原 Gauss 首根有效，未按每根另付 \(\log\beta\)。

可给每个电面用不同的虚相对位移 \(\epsilon_e\)，磁面用任意单位相位。取 \(\epsilon=\sup_e|\epsilon_e|\le\epsilon_0\)，\(\theta=1-C_*\epsilon^2\)。扇区投影 \(E\) 要与全部因子对易。一般面系数仍可取整组电角色，空间常系数还可同时取空间动量。DCR9 的张量积给任一复步
\[
       U'=R V_1 A D^{\theta/2} J D^{\theta/2} A V_2,
       \qquad \|J\|\le1 .
 \tag{DCR11}
\]
\(V_i\) 是磁半相位。\(J\) 在各边表示的张积上为复标量，因而保留 Gauss 与中心。若要投空间动量，这些相位和系数都须保相应平移。各分数幂仅用于已有正算子的谱估计。

在 \(E\) 内取第 \(j\) 外幂，把 \(A,D\) 的相应外幂记为 \(A_j,D_j\)。对单位向量 \(v\)，由于 \(\|A_jv\|\le1\)，对 \(D_j\) 的谱测度补零到质量一，用凹性得
\[
 \langle A_jv,D_j^\theta A_jv\rangle
 \le\langle A_jv,D_j A_jv\rangle^\theta .
 \tag{DCR12}
\]
外幂与此正幂交换，按 \(D\) 的本征基可直接核对。因此 DCR11 夹住收缩 \(J\) 的两个因子给
\[
 \left\|\bigwedge^j U'\right\|
       \le R^{j(1-\theta)}\left\|\bigwedge^j U\right\|^\theta .
 \tag{DCR13}
\]
对真实 \(L/2\) 步相乘，\(\epsilon=2|t|/L^2\)。记本扇区内 \(U^L\) 根为 \(e^{\lambda_i}\)，降序计重，\(s_i=s_i(E B_t)\)。则
\[
 \boxed{\begin{aligned}
 \prod_{i\le j}s_i^2
 &\le R^{jL(1-\theta)}
                   \exp\!\left(\theta\sum_{i\le j}\lambda_i\right)
 \le \exp\!\left(Cjt^2+\theta\sum_{i\le j}\lambda_i\right),\\
 \sum_i s_i^{2p}&\le e^{Cpt^2}\sum_{i\in E}e^{p\theta\lambda_i}
                                      \qquad (p>0).
 \end{aligned}}\tag{DCR14}
\]
首行用 \(LN(2t/L^2)^2=12t^2\)。次行先取有限前缀。对两个降序对数列，所有前缀和支配给每个 \(a\) 的 \(\sum(v_i-a)_+\) 支配，因它是各前缀减去长度乘 \(a\) 后的最大值。乘 \(p^2 e^{pa}\) 对 \(a\) 积分，再让前缀增长。零奇异值按负无穷取。任意分步相位只要电面相对位移上端相同，结论不变。纯磁相位可取 \(\theta=1\) 且无 \(e^{Cpt^2}\) 费用。

整周用同一证明，每步相对位移上端 \(|t|/L^2\)，去掉奇异值平方，右边仍为同形上端。全程没有对复步宣称正性，也没有把原一步的奇异向量固定给全部频率。

## 4　哪些扇区可以舍去

### 4.1　整圆中心相位

对中心子群 \(H\le G=\mathbb F_2^3\)，\(E_H=|H|^{-1}\sum_{g\in H}C_g\)。带 \(g\) 电缝的测度 \(\mu_g\) 用普通配分作分母，\(\tau_g=\|\mu_g\|\)，\(d_H=|H|^{-1}\sum_{g\in H}\tau_g\)。按 SS1，\(1/|H|\le d_H\le1\)。令 \(F\) 为 SS6 用的等变号，与原号相异概率 \(O(1/X)\)。\(x\) 对整体中心不变，给 \(x\) 后 \(F\) 在每条 \(H\) 轨道内均匀。故
\[
 \begin{aligned}
 Q+O(1/X)&\ge E[1-1/|HF|]
       = |H|^{-1}\sum_{g\in H}\Pr(gF\ne F),\\
 1-d_H&\le Q+C/X .
 \end{aligned}\tag{DCR15}
\]
首行先对给 \(x\) 的轨道质量 \(p_o\) 用 \(p_o^2\le p_o\)。换号只改两份碰撞中的任一份。次行用 [SS20](../physical-sheet186/JUMP.md) 的 \(\tau_g\ge\Pr(gF=F)-C/X\)。换为重复窗的原号只差 \(O(1/X)\)。

对任何上述扇区并 \(E\) 及 \(1/2\le\theta\le1\)，
\[
 \sum_{i\in E}e^{\theta\lambda_i}
       \le e\sum_{i\in E} e^{\lambda_i}+C .
 \tag{DCR16}
\]
在 \(\lambda_i\ge-1\) 逐项比较，其余用 B1 在实步 \(1/4\) 的 HS 平方。因而
\[
 \frac{\|(I-E_H)B_t\|_{\rm HS}^2}{\mathcal X}
  \le C e^{Ct^2}(1-d_H+X^{-1})
  \le C e^{Ct^2}(Q+X^{-1}).
 \tag{DCR17}
\]
同一式若取非零空间动量的并，右边可改为 \(C e^{Ct^2}/X\)，用 EC2 的非零动量实迹。

令 \(x_g\) 用带缝作用，缝上的真实半迹先乘中心号，仍乘 \(\beta/L^2\)。同一闭合 \(C_g\) 和同一复步给
\[
 \boxed{\quad
 \left|E_\rho e^{itx}-\int e^{itx_g}d\mu_g\right|
   \le C e^{Ct^2}(1-\tau_g+X^{-1})
   \le C e^{Ct^2}(Q+X^{-1}).
 \quad}\tag{DCR18}
\]
取 \(H=\{0,g\}\) 且 \(g\ne0\)，两迹之差插 \(2(I-E_H)\)，用整周 DCR14 的迹范数。包括 \(|t|\le cL^2\) 的所有频率，另可和二取小。任意空间变号的实面系数 \(b_p\) 也适用，只须两边都改为按 \(b_p\) 加权的作用，并把指数中的 \(t^2\) 改成 \(t^2\max_{p\text{ 跨片}} b_p^2\)。此时须有 \(|t|\max_{p\text{ 跨片}}|b_p|\le \epsilon_0 L^2\)。缝落在哪一个实际时间间隙可预定。若只标磁面，迹范数直接给 \(1-\tau_g\)。这个结论允许带缝**作用值**，没有比较把缝面当普通面重读的值。

### 4.2　同一张三半表有二次消去

记 \(A=B_{s/2},D=B_t,B=B_0\)。原三半的联合倾斜正是
\[
 \Psi(s,t)=E e^{isx+itY}
     =\mathcal X^{-1}\int F(A,D,B)\,dW,\qquad F(a,d,b)=a^2d/b .
 \tag{DCR19}
\]
取 \(P\) 为中心、空间平移或二者乘积的子群平均，作用于末端片。写 \(A'=AP,D'=DP,B'=BP\)，这是对末端的共同群平均。核元落在凸锥 \(b>0,\ |a|,|d|\le b\) 内。定义
\[
 d_P=\|B'\|_{\rm HS}^2/\mathcal X,\qquad
 \Psi_P=(d_P\mathcal X)^{-1}\int F(A',D',B')\,dW .
 \tag{DCR20}
\]
它用群商上的实桥权。条件于两端，以实半核加权选末端的相对群元，每只臂各选一次。分母是商表的实迹，\(|\Psi_P|\le1\)。不可先按均匀群元平均三个**条件**相位。

沿线段增量 \((h,k,l)\)，有
\[
 F''=\frac1b\left[2d(h-al/b)^2+4ak(h-al/(2b))\right],
 \qquad |F''|\le 8(|h|^2+|k|^2+l^2).
 \tag{DCR21}
\]
在撇号处 Taylor，导数系数沿群轨道常数，各增量在轨道上和为零，故一阶项积分严格消去。余项得
\[
 \left|\Psi-d_P\Psi_P\right|\le
 \frac4{\mathcal X}\left(\|A-A'\|_{\rm HS}^2+
      \|D-D'\|_{\rm HS}^2+\|B-B'\|_{\rm HS}^2\right).
 \tag{DCR22}
\]
于是空间平移全平均记 \(P_{\rm tr}\)，沿 DCR17 及归一差，对任一固定 \(\nu\)
\[
 \boxed{\quad \sup_{|s|,|t|\le\nu}|\Psi-\Psi_{P_{\rm tr}}|\le C_\nu/X,
 \qquad
 \sup_{|s|,|t|\le\nu}|\Psi-\Psi_{P_{\rm tr} E_H}|
        \le C_\nu(1-d_H+X^{-1})\le C_\nu(Q+X^{-1}) .\quad}
 \tag{DCR23}
\]
点规商上空间平移与中心对易，两个中心切口位置之差就是点规。由 DCR3，任一中心群和任一有界频率给直接原式 (29) 检验
\[
 c_\nu |\Psi-\Psi_{P_{\rm tr} E_H}|-C/X
            \le C_h(n)+C(1-\Gamma_n).
 \tag{DCR24}
\]
该检验受 DCR23 第一重上端限制，不能在 \(1-d_H\to0\) 上声称它能抓到固定下降。DCR23 是单频或频率上确界，不直接控制无界实轴上的总变差。下一节用另一种范数处理积分。

## 5　按原实谱计算所需的秩

置 \(\ell=\log M\)，\(m_0=\#\{i:\lambda_i\ge-1\}=M+O(1)\)。在全空间作 DCR14 的外幂，固定充分小的 \(\kappa>0\)，取实际整步长 \(vL=2\lceil L/(2\kappa\ell^{1/3})\rceil\)。用 B1 在 \(v/2\) 处的 HS 界，减小 \(\kappa\) 即得
\[
 \sum_{i>m_0}e^{v\lambda_i}\le C M^{1/16},
 \qquad
 \lambda_{m_0+k}\le -c\ell^{1/3}\log k\quad(k\ge M^{1/4}).
 \tag{DCR25}
\]
第二项将前 \(k\) 项都下估为第 \(k\) 项，取对数。这里 \(v\asymp\ell^{-1/3}\)，固定倍数可按 B1 的有效范围先取足。

对 \(j=m_0+u,\ u\ge 2M^{1/4}\)，末 \(\lceil u/2\rceil\) 项都满足 DCR25。前面各根至多 \(c=O(1)\)。所以
\[
 s_j(B_t)^2\le
       C\exp\!\left(Ct^2-c_1\,\frac{u}{m_0+u}\ell^{1/3}\log u\right).
 \tag{DCR26}
\]
这一步保留了尾根的**乘积**。若只估每段的平方和，DPL62 在 \(j\) 刚超过 \(M\) 时尚未给 \(\log u\) 一项。令 \(B_t^{[r]}\) 为前 \(r\) 个奇异方向。对 \(2M^{1/4}\le d\le m_0\) 及 \(\theta\ge1/2\) 有
\[
 \frac{\|B_t-B_t^{[m_0+\lceil d\rceil]}\|_{\rm HS}^2}{\mathcal X}
      \le C\exp(Ct^2-c_2 d\ell^{4/3}/M).
 \tag{DCR27}
\]
在 \(d\le u\le m_0\) 用 \(u/(m_0+u)\ge d/(2m_0)\)。其余用 \(u^{-c_1\ell^{1/3}/2}\) 的积分，除以 \(\mathcal X\asymp m_0\) 后至多 \(C\exp(-c_3\ell^{4/3})\)。同样在 \(r=M\) 时对 \(u\ge2M^{1/4}\) 的首段求几何和，小的 \(u\) 和 \(m_0-M\) 只用 \(s_j^2\le C e^{Ct^2}\)，得
\[
 \frac{\|B_t-B_t^{[M]}\|_{\rm HS}^2}{\mathcal X}
                  \le C e^{Ct^2}\ell^{-4/3}.
 \tag{DCR28}
\]
这是平方误差，DPL63 的一般相位上端为 \(O(\ell^{-1/3})\)。强化限于具有 DCR11 的相位。

还可先取一张与频率无关的物理名单。令 \(\Pi_D\) 保留零空间动量，及实谱中有 \(\lambda_i\ge-D\ell\) 的所有非零空间动量。每个动量下保全部电角色及整扇区。由 EC2，在任意固定 \(a>0\) 的相容实际步 \(a_L\to a\) 上非零动量热和为 \(O_a(1)\)。所以对每个固定 \(D>0\)
\[
 \begin{gathered}
 \#\{\text{保留动量}\}\le1+C_a M^{D a_L},\qquad \#\{\text{保留动量}\}=M^{o(1)},\\
 \frac{\|(I-\Pi_D)B_t\|_{\rm HS}^2}{\mathcal X}
      \le C e^{Ct^2} M^{-1-D/4}.
 \end{gathered}\tag{DCR29}
\]
第一行先定任意小的 \(a>0\) 再取原限序，名单本身不依赖 \(a\)。第二行在所有删去扇区用 DCR14，留下 \(e^{\lambda_i/4}\) 作热和。这一比较不能把 \(\Pi_D\) 改为同一扇区内只保低实根。投影到这些完整扇区后再取前 \(r\) 个奇异方向，平方误差至多 DCR27 与 DCR29 之和，因投影原秩 \(r\) 近似给一个可用近似。

## 6　不反演 \(x\) 就能算未平滑积分

### 6.1　补半的高频尾

只保留原圆上的 \((x,W)\) 真联合分布。给定 \(W\) 后 \(Y\) 与 \(x\) 独立，记 \(f_z\) 为给 \(x=z\) 的 \(Y\) 密度，\(P\) 为 \(x\) 原律，\(d=E_P f_z\)。定义
\[
 j(a,b)=\frac{ab}{a+b+M^{-1}},\qquad
 \mathcal I=\iint j(f_z(y),d(y))\,dP(z)dy,\qquad
 Q\ge c[\mathcal I-p_{\max}]_+^4 .
 \tag{DCR30}
\]
直接用 DPL50–51。此处 \(j\) 的两个自变量非负。定义所有所需的 \(E[\cdot\mid x=z]\) 都用真实原律，改成 DPL8 的 \(Z=(U_1,U_2)\) 也成立。

对 \(1\le N_0\le c\sqrt V\) 有
\[
 \int_{|t|>N_0} E_W |a_t(W)|^2\,dt
       \le C(e^{-cN_0^2}+e^{-cV}).
 \tag{DCR31}
\]
为核实无界频段，沿 [DMO9–11](../physical-mode182/README.md)、DPL9、70，在第三份严格内部取 \(\gtrsim V\) 根互不共面的时间边。给其余边 \(W_*\) 后，\(Y\) 是平移加 \(2/\sqrt V\) 倍独立和，单项密度正比于 \(e^{-w}\sqrt{w(2b-w)}\)，\(b=\beta|\text{六钉}|\)。先用条件 Jensen 将平方移入 \(W_*\)。好外部有固定比例 \(b\ge3\beta\)。每个这样的密度有固定区间的均匀分量，因而在频率 \(u\) 的模至多 \(\exp[-c\min(u^2,1)]\)，由均匀分量的 sinc 直接得到。密度二范有界。在 \(|t|\le\sqrt V\) 用乘积得 \(e^{-ct^2}\)。更高频保一根用 Plancherel 付 \(C\sqrt V\)，其余付指数小量。坏外部的概率至多 \(Ce^{-cV}\)，一根上端 \(C\sqrt V(1+b^{-1})\) 可给整和密度上端，也给平方积分上端。该固定根在原两半边缘里有 \(E b^{-2}\le Ce^{12\beta}\)，由 DPL70 后的对面平行边球体积估计。Cauchy 及 \(\beta=O(\log L)\) 吸收损失。该尾界只用于实际半圈，未用于截秩核。

### 6.2　不付盒长，也不付端片密度倒数

任取 \(|t|\le N_0\) 上的核近似 \(\widetilde B_t\)，包括实点。可令负频率用正频率的共轭。置
\[
 \begin{aligned}
 \widetilde a_t&=\frac{\widetilde B_t}
            {\max(|\widetilde B_0|,|\widetilde B_t|)},\qquad 0/0=0,\\
 u_z(y)&=\left[\Re\frac1{2\pi}\int_{-N_0}^{N_0}e^{-ity}
              E[\widetilde a_t(W)\mid x=z]\,dt\right]_+,\qquad
 d_*(y)=E_P u_z(y),\\
 E_*&=\iint (u_z-f_z)^2\,dP(z)dy
       \le C\bigg[e^{-cN_0^2}+e^{-cV}
       +N_0\sup_{|t|\le N_0}
       \frac{\|\widetilde B_t-B_t\|_{\rm HS}^2}{\mathcal X}\bigg].
 \end{aligned}\tag{DCR32}
\]
确实 \(B_0|\widetilde a_t-a_t|\le2|\widetilde B_t-B_t|+|\widetilde B_0-B_0|\)，因为最大值改变至多两个输入误差之最大者。\(\widetilde B_t=0=\widetilde B_0\) 也成立。平方后 DCR2 正好消去分母。条件平均收缩二范，再用 DCR31、Plancherel 和取实部及正部的收缩。若需明确可测选择，可按实核频率网作分段常数逼近，固定格上 \(B_t\) 在 HS 范数连续，且 \(\|\partial_t B_t\|_{\rm HS}/\sqrt{\mathcal X}\le12\beta L^2\)。网点分别作秩选择，网再细到额外误差可忽略。这里无联合本征向量可微的前提。

关键是 **\(u_z,d_*\) 不必再归一或可积**。令 \(\widetilde{\mathcal I}=\iint j(u_z,d_*)\,dP(z)dy\)。则
\[
 \boxed{\qquad
 |\mathcal I-\widetilde{\mathcal I}|
           \le 2\sqrt{M E_*}+ C M E_* .
 \qquad}\tag{DCR33}
\]
证明分两步。固定 \(b\)，有 \(|j(a,b)-j(a',b)|\le |a-a'|\,b/(b+M^{-1})\)。在 \((f_z,d)\) 处两个一阶偏导分别以 \(d/(d+M^{-1}), f_z/(f_z+M^{-1})\) 为上端，平方积分各不超过 \(M\)，因 \((b/(b+M^{-1}))^2\le M b\)。导数不乘误差的项不用积分。其次正象限内每项二阶偏导的模至多 \(2M\)，由 \(j_a=b(b+M^{-1})/(a+b+M^{-1})^2\) 及对称式可验，或对混合项用 \(j_{ab}=(2ab+(a+b)M^{-1}+M^{-2})/(a+b+M^{-1})^3\)。故一阶展开的余项至多 \(C M[(u_z-f_z)^2+(d_*-d)^2]\)。对 \(P\) 用 Jensen 即得。也可先在有限区间再增大，非负性给积分存在。这里没有用假定近似表有单位质量的全变差上端。

对任意固定 \(P_*>0\)，取 \(N_0=A\sqrt{\ell}\) 使 DCR31 的余项为 \(O(M^{-2P_*-4})\)，再按 \(A,P_*\) 取充分大的固定 \(D,J\)，在 \(\Pi_D\) 上取
\[
 \boxed{\begin{gathered}
 r=M+\lceil J M/\ell^{1/3}\rceil,\qquad
 \widetilde B_t=(\Pi_D B_t)^{[r]},\qquad
 |\mathcal I-\widetilde{\mathcal I}|=O_{P_*}(M^{-P_*}),\\
 c[\widetilde{\mathcal I}-C_{P_*}M^{-P_*}-p_{\max}]_+^4
               \le C_h(n)+C(1-\Gamma_n).
 \end{gathered}}\tag{DCR34}
\]
确实 DCR27 中的指数压到 \(-c_2 J\ell+CA^2\ell+O(1)\)，DCR29 同样可选。DCR32–33 得首行，DCR30、3 得次行。DPL55 加独立噪声时，可改为给加噪声后的 \(x\) 作条件平均，补半频率乘相应特征函数。若是真实未平滑表则无噪声费用。数值上若需截断 \(y\)，真密度在 \([0,12\beta L^2]\) 外为零，可只在此区间积分并用同一误差。读取 \((x,W)\) 仍保留同一根原场的连续条件律，DCR34 没有计算这张表的复杂度。只给 DPL54 的两频表且两轴都先截秩时，不能直接声称此误差。

## 7　用伴随管辨认中心缝

### 7.1　带缝也可支付同一簇的全部费用

令 \(\eta_p=\pm1\) 是时间与空间方向的电缝背景。对 \(g\in G\)，每个 \(g_i=1\) 在一张横向贯满的 \(ti\) 面缝变号。它是闭二上链。记 \(s_{g,p}=1-\eta_p\Re U_p\)。任意指定面集 \(D\)、\(0<u<1\) 有
\[
 \int \exp\!\left(u\beta\sum_{p\in D}s_{g,p}\right)d\mu_g
                      \le (1-u)^{-C|D|}.
 \tag{DCR35}
\]
普通圆就是 [RING (14)](../../2026-12-14/physical-holonomy108/RING.md)。带缝时先把系数按 \(D\) 改成 \((1-u)\beta\)。用真实换元把全部电缝移到同一时间闭合处，改动系数仍在原位置。两张完整片切成两半，两个实路径核在一端相差 \(C_g\)，共同切片的磁权仍各半。按两片作 HS Cauchy，两个平方范数给各半镜向复制的**普通**圆。若复制后的面集为 \(D_1,D_2\)，切片面在两圆各出现一次，故 \(|D_1|+|D_2|=2|D|\)。普通上端取几何平均即得。在这里不能先除以 \(\tau_g\)。令 \(u=1-1/\beta\)，推得
\[
 \mu_g\left\{\sum_{p\in D}s_{g,p}\ge |D|\right\}
          \le \exp[-(\beta-C\log\beta)|D|]
                 \quad(\beta\text{ 充分大}).
 \tag{DCR36}
\]
这一步不需事先指定哪一张面坏，整个面集的和足够。

### 7.2　穿过每个横向位置

选一条空间轴 \(i\)。取 \(t,i\) 两向全绕，余两向各为含 \(w\) 个连续顶点的开链，\(1\le w<L\)。保留这块乘积复形内的所有伴随边。可等价读其点规商；若需由短圈构造标架，按 [TW11](../physical-twist151/README.md) 在相应小立方补邻近伴随环。以下计数按给伴随边。任选实际伴随边的可测提升 \(v_e\)，令 \(a_p=\Re v_{\partial p}\)。真实缝面值为
\[
       \eta_p\Re U_p=(-1)^{b_p}a_p,\qquad
       b=\eta^{(2)}+dh,\qquad db=0,\qquad
       \sum_{p\in T_{t i}}b_p=g_i\pmod2 .
 \tag{DCR37}
\]
\(\eta^{(2)}\) 为 \(\eta\) 的二元指数，\(h\) 是未知边号。\(T_{ti}\) 是任意固定横坐标下的完整二环面。给所有闭二上链 \(b'\) 计算 \(\sum_p (1-(-1)^{b'_p}a_p)\)，选最小者 \(\widehat b\)，报 \(\widehat g_i=\langle\widehat b,T_{ti}\rangle\)。平局可按预测的有号实面值字典序筛，某面零半迹在有限格零测。换提升给候选同时加边余边界，故目标位不变，点规也不变。没有把最小者看成原条件律。

在差 \(b+\widehat b\) 中，以同属一只三胞为邻分连通分量。每个分量 \(D\) 独自闭，因一只三胞内的非零面都属同一分量。把 \(\widehat b\) 只在 \(D\) 翻号仍可行，极小性给
\[
        \sum_{p\in D}s_{g,p}\ge |D| .
 \tag{DCR38}
\]
如果报错，有一分量在基准二环面上配对为一。平行环面之间由逐格平移扫出的三链连结，故该分量在每张平行环面上配对都为一，至少含 \(w^2\) 张面。每面至多二十个邻居。以基准二环面上 \(L^2\) 个可能起面之一为根，用生成树深度优先遍历，大小 \(k\) 的连通面集至多 \(20^{2k}\) 种。对每个集合用 DCR36，累加几何尾，
\[
 \boxed{\quad
  \mu_g\{\widehat g_i\ne g_i\}\le
       C L^2 \exp[-(\beta-C\log\beta)w^2]=:\varepsilon_w .
 \quad}\tag{DCR39}
\]
同一选择器适用所有 \(g\)，也适用 SS1 的未归一和。没有用给坏端片后还能支配簇的断言。面积费用来自闭差分量穿过平行环面，与格距上大 Wilson 圈的面积律无关。

任意固定 \(p>0\)，只要 \(w^2(\beta-C\log\beta)\ge (2+p)\log L\) 即可使右侧 \(O(L^{-p})\)。DCR1 下总可取 \(w=O_p(1+\sqrt{\log L/\beta})\)。若另接 [CY34](../physical-cylinder148/README.md) 的 \(\beta=(11/(3\pi^2)+o(1))\log(1/a_{\rm lat})\)，按固定物理前缀先细化，可取 \(w=3\) 得 \(L^{2-33/\pi^2+o(1)}=o(L^{-1})\)。没有从 \(\beta=O(\log L)\) 推出这个斜率。

### 7.3　整圆与开段的相反测试

对 \(g_i=1\)，取 \(D_g=\{\widehat g_i=1\}\)，则
\[
 \mu_g(D_g)-\rho(D_g)\ge\tau_g-2\varepsilon_w
                   \ge1-2Q-C/X-2\varepsilon_w .
 \tag{DCR40}
\]
但在任意留固定正补长、按提升标架读的真时间段上的任意记录 \(R\)，
\[
      \|\mu_g|_R-\rho|_R\|_{\rm var}\le C_R(Q+1/X).
 \tag{DCR41}
\]
可把报告段略扩大来放 SS18 的重复窗，余隙另放两窗。固定号部分按 SS18 只付 \(O(1/X)\)，普通移动号质量 \(\le 2Q+O(1/X)\) 由 DCR15，带缝移动号质量由总量 \(\tau_g\le1\) 与固定号比较付同阶。这里总变差为差测度全质量，常数可只依留空宽度。用伴随边时提升与移缝无关。若 \(Q\to0\)，DCR40–41 给出了同一只管上的整圆与任意固定空隙的区别。DCR18 另说明对整圆作用施加有界频率不能复制这只检验。未声称整圆有号作用的两密度在全变差意义下相同。

在原普通圆的半周，取 \(t\) 为闭区间，余三向同 DCR37。另给两端片可缩圈的基本面号，相当于固定 \(b'\) 在两端切向面上的值，提升与片上选法一致。按同一最小化，读基准 \(t i\) 条带 \(\Sigma\) 的奇偶。差分量在两端切向面为零，所以平移条带时扫出的三链另两块端面贡献为零。所有 \(w^2\) 条带的配对仍相同。完全相同的证明给
\[
 \Pr_\rho\{\langle\widehat b,\Sigma\rangle
           \ne h(\Gamma_i(0))+h(\Gamma_i(L/2))\pmod2\}
                  \le\varepsilon_w .
 \tag{DCR42}
\]
其中 \(\Gamma_i\) 是条带两端的直绕路。它给 TW12 的一位，三向并用只付 \(3\varepsilon_w\)。给端片点规商时可按已知的伴随标架配齐同一提升；单片环位可留空，和由条带读。只在原圆给端点后真桥平均的意义下有此错率。TW13 在同一格要求几乎处处无错，和此式相容。

### 7.4　同一分母上可把补半作用换成伴随条件均值

这是对 DCR39 的另一种使用，不需裸对数斜率。给普通整格全部伴随边 \(C\)，按真实条件律独立取两份提升 \(U,U'\)。令 \(\mathcal R\) 是其有号半迹不同的面集，实际上是某边差的余边界。对任何 \(k\) 张确定面 \(D\)，用两份面价和在差面上等于二、两边缘 Cauchy 和 RING (14)，有
\[
 \Pr(D\subset\mathcal R)\le \exp[-(\beta-C\log\beta)k].
 \tag{DCR43}
\]
和 [MS47–49](../physical-multiscale149/README.md) 一样，对任一闭且上同调为零的差分量 \(J\)，同时在两份提升上乘一只固定填充 \(a,\ da=J\)。按差集选取分量和填充，差集不变，二者作用在 \(J\) 上交换，其余不变。条件于 \(C\) 的权乘积不变，且操作可逆。

令 \(x_b=\beta L^{-2}\sum_p b_p(1-\Re U_p)\)，\(b_p\) 为任意确定实系数。记 \(\bar x_b=E[x_b\mid C]\)。分量对 \(x_b(U)-x_b(U')\) 的贡献在上述对合下单独变号，故不同可填充分量的交叉项为零。任一不平凡上同调分量至少 \(L^2\) 张面，因为某一坐标二环面配对为一，须穿过全部平移面。这里用四环面的二同调由六张坐标二环面生成，也可将每根圆链复形缩到一点和一根绕边后作张积。所有不可填充分量一起的平方至多 \(24\beta^2\sum b_p^2\)，它们出现的概率至多 \(C V e^{-c\beta L^2}\)。可填充分量 \(J\) 的贡献平方至多 \(4\beta^2|J|\sum_{p\in J} b_p^2/V\)。按每张起面求和，用 DCR43 及连通计数，得到
\[
 \boxed{\quad
 E|x_b-\bar x_b|^2\le
   \frac{C\beta^2}{V}\left[e^{-(\beta-C\log\beta)6}
             +V^2 e^{-c\beta L^2}\right]\sum_p b_p^2 .
 \quad}\tag{DCR44}
\]
首项用非空闭分量至少六面。取一张面，其所在四只三胞各需至少另一面，四者不同。若总数只有五，选任一新面，它与起面共享一只三胞；它仍需三个新邻居，故五面必须两两共三胞。等价地对偶格中五张方形需两两共边，每条边恰被另一张使用。取一张方形的两条对边，沿这两边的另两张方形不可能共边。确实它们离开基方形时，要么向外共面延伸，要么进入垂直方向，所在的两个相对横坐标层不相交。周期至少八排除环绕返回。由此至少六面。单边变号恰给六面，计数本身不能再多一张。

把 \(U_1,U_2\) 或 \(U_1,Y\) 每次拼成普通真圆，可分别取 DCR44 的条件均值。两只拼法可共享一半，**不**宣称三个补半的提升在给全部伴随后仍有同一条件律。记 \(E_0\) 为 DCR44 右侧在 \(|b_p|\le2\) 的共同上端。若 DPL55 两个坐标各加独立核 \(g_\nu\) 后再比较，用 \(\|g_\nu'\|_1\le C\nu\) 的平移上端及 DPL58，
\[
      |\mathcal I_\nu-\mathcal I_\nu^{\,{\rm Ad}}|
                    \le C\nu\sqrt{E_0}.
 \tag{DCR45}
\]
两数分别用原两半及第一、第三半拼出的全伴随条件均值，联合基律由原三半按伴随边推前。仍要用真实 Wilson 条件权，不能换为伴随表示的另一个 Wilson 模型。这个上端对固定频窗无条件趋零。DCR44 本身不容许对未经平滑的任意不连续解码器作相同替换。

### 7.5　局部伴随读数与不加噪声的原积分

事实上，DCR44 中每张面所用的条件平均可在固定格距邻域内近似。令 \(q_p=\Re U_p\)，\(C_{p,r}\) 只含以面起点为中心、最大坐标半径 \(r\) 的闭立方内的伴随边，\(16\le r<L/8\)。记 \(m_p=E[q_p\mid C]\)，\(m_{p,r}=E[q_p\mid C_{p,r}]\)。则
\[
 E|m_p-m_{p,r}|^2\le C_1 e^{-c\beta r}.
 \tag{DCR46}
\]
给 \(C_{p,r}\) 条件独立抽两份整场，写撇号区别第二份。先分别给两份的全伴随再条件平均，有
\[
 2 E|m_p-m_{p,r}|^2= E[(m_p-m'_p)(q_p-q'_p)] .
 \tag{DCR47}
\]
在闭立方内考虑两份的面号差，仍为相对边号的余边界。若 \(p\) 不在差集中，右侧被积项为零。若含 \(p\) 的分量少于 \(r/4\) 面，则分量和其邻接三胞全在内侧。延零后闭，在内侧小对偶立方中可填充，按 MS47 之后的逐坐标压缩取确定填充。两份同时乘填充符号，所给伴随边及各自全部伴随场不变，只有该分量交换真实面号，原两份权乘积不变。该项变号故贡献为零。余下分量的概率按 DCR43 的边缘证明和以 \(p\) 为根的连通计数上控，得 DCR46。不同于直接在一只局部立方最小化，此处 \(m_{p,r}\) 仍按普通圆边缘求条件均值。

置 \(x_b^{(r)}=\beta L^{-2}\sum_p b_p(1-m_{p,r})\)。对 \(|b_p|\le2\)，用 Cauchy 及 DCR44 有
\[
 E|x_b^{(r)}-x_b|^2
        \le 2 E_0+C\beta^2 V e^{-c\beta r}=:E_r .
 \tag{DCR48}
\]
可取 \(r=\lceil C'(1+\log L/\beta)\rceil\)，使末项至多 \(e^{-7\beta}\)，若接 CY34 则 \(r\) 为固定格步数。使用两张普通拼圆各自的这只表，记给 \(x^{(r)},Y^{(r)}\) 加独立 \(g_\nu\) 后按 DPL55 算的数为 \(\mathcal I_\nu^{(r)}\)。另记 \(\mathscr C\) 为**原三半**全部伴随边，\(\mathcal I_\nu^\circ\) 是给 \(E[(x,Y)\mid\mathscr C]\) 的两个坐标加同样独立噪声后算的数。对未平滑 DCR30，\(\nu\ge1\) 时有
\[
 \boxed{\begin{aligned}
 |\mathcal I-\mathcal I_\nu^{(r)}|&\le C(\nu^{-2}+\nu\sqrt{E_r}+e^{-cV}),\\
 |\mathcal I-\mathcal I_\nu^\circ|&\le C(\nu^{-2}+\nu^2 E_0+e^{-cV}).
 \end{aligned}}\tag{DCR49}
\]
第一行用局部预测，第二行允许全局联合条件均值。分别取 \(\nu=E_r^{-1/6}\) 与 \(E_0^{-1/4}\)，在上述 \(r\) 上得 \(e^{-2\beta+O(\log\beta)}\)、\(e^{-3\beta+O(\log\beta)}\) 的绝对误差。

证明两式共有的第一项。在 \(U_1,Y\) 的严格内部各留一张时间边网，给其余全部边后两网相互独立，因为只额外出现端片分母。按 [DTX32–33](../physical-twist183/README.md)，除了 \(Ce^{-cV}\) 的总质量，每网各选得 \(\gtrsim V\) 根的独立均匀分量。每网的选中根分成两组，各有 \(\gtrsim V\) 根，系数分别为 \(1/\sqrt V,2/\sqrt V\)。每组和密度单峰、峰高有界，因而一阶分布导数的全变差有界。两组卷积使二阶分布导数的全变差也有界。与其他读数相加及按余边混合均不增大这个上端。于是好部分每一坐标的二阶平移差分一范至多 \(C v^2\)，可先将密度光滑化、积分二次导数再取极限。\(g_\nu\) 对称且二阶矩为 \(O(\nu^{-2})\)。逐坐标卷积并用 DPL58 给首项。

局部版余项按 DCR45 的一阶平移比较。全局版令 \(K_\nu=g_\nu\otimes g_\nu\)，因 \(\operatorname{sinc}^4\) 及其前两阶导数无穷远处均为 \(O(|v|^{-4})\)，故 \(\|\partial_i\partial_j K_\nu\|_1\le C\nu^2\)。在条件均值处对平移的 \(K_\nu\) 作二阶余项展开，一阶项给 \(\mathscr C\) 后消去。联合条件均值的均方误差至多两张普通拼圆的条件均值误差和，因为两只较小的条件域都含在 \(\mathscr C\) 内。故总一范误差至多 \(C\nu^2E_0\)，再用 DPL58。两版都没有把三个条件提升取独立，也没有把局部 \(\mathscr C\) 的边缘改成开盒律。

## 8　反查、物理限序及复算

**复步条件不能删。** 取两状态均匀平均 \(\Pi\)，\(U=(1-r)I+r\Pi\)，\(0<r<1\)。非平凡交换角色以 \(v=(1,-1)/\sqrt2\) 表示。令 \(J=\operatorname{diag}(1,-1)\)，每一步在两状态不同时标负号。相位步 \(J U J\) 仍与状态交换对易，逐项模与真核相同。可是
\[
 \|(J U J)^{L/2}v\|^2=1,\qquad
          \|U^{L/2}v\|^2=(1-r)^L .
 \tag{DCR50}
\]
同一个加法读数沿闭路取模二恒消去，沿半圈暴露端点差。可用每次变动收取 \(\pi/t\) 实数做到固定频率，原实步和非负转移仍在。它缺少 DCR9。DMM118–125 与 DPL37–48 的异或、偶数填充及稀少标记也没有提供这种单面卷积比较。核对 DPL45–47 时，五块的列 \((1,0),(1,e_i)\) 同时在整数和模二上可逆，保留四个总和相同；四个补半是给本轴端片才各自独立。出现概率应按五块每块强度 \(\log3/8\) 及四只补半各强度 \(\log3\) 计算。这些例子仍阻止用一次正重叠单独下结论。DCR14 只约束实际对易扇区，尚未排除在同一零动量、零电角色内有许多难辨的号。

**照妖镜。** 紧致 \(U(1)\) 的同向全边平移一角，所有面及作用不变，绕线多一个相位。伴随边恒定，DCR37 的二值提升机制不能照搬。电卷积比较本身也不提供非阿贝尔隙。去规和谐和的 \(n_c=1,3\) 色自由 Maxwell 有 \(3n_c(V-1)\) 个实平方项，故 \(\operatorname{Var}x=3n_c(V-1)/(2V)\)。保紧圆整数通量时三色 \(\varrho^{-3}\) 的三迹比为 \(64/27\)，不替入 S1。按 [DMM126](../physical-moment185/README.md)，纵长 \(x_b\) 的首模
\[
 a_{\rm lat}E=2\operatorname{arsinh}(\sin(\pi a_{\rm lat}/x_b)),\qquad
 x_b E\to2\pi,\qquad \lambda_{\rm aux}^{(2)}=8\sin^2(\pi a_{\rm lat}/x_b).
 \tag{DCR51}
\]
先在固定盒细化。固定第三宽，方盒 \(x_b=Y_b\) 增长时 \(Y_b E\to2\pi\)；固定两个横宽再长 \(x_b\) 时 \(Y_b E\to0\)。只长传递时间而固定空间，能量留在 \(2\pi/x_b\)。三色只改重数。固定形状共形表 \(1+3e^{-s/2}\) 的三迹差为 \(3e^{-1/2}(1-e^{-1/2})^2>0\)，可同时有无隙物理极限。两味伴随 Banks–Zaks 的形式两圈式 \(2-40z\) 在 \(1/20\) 消失不判相。热 \(\mathcal N=4\) 的反周期自旋结构须随换轴搬运，超迹不能提供这里的正测度。积去物质后 DCR11 的纯 Wilson 分解须重核。三维 Ising 解禁闭临界的热宽 \(Z_c=1/T_c\) 固定，增长其它三轴时 \(Z_c/u_j\to0\)，固定裸 \(N_\tau\) 先细化则 \(N_\tau a_{\rm lat}\to0\)，都不沿 DCR1 四轴同比。正弦余弦双模在首模和 \(k=\pi/2\) 都可有逐点平方和 \(2/V\)，后者辅助二次根为四。\(4\sin^2(\pi/L)\ll1/\beta\) 时不能把裸 \(1/\beta\) 残差乘 \(a_{\rm lat}^{-2}\) 当作质量。式 (58) 的乘子导数、有序色括号及混合项均未删或逐项定号。

**复算。** 项目根运行下列命令，或在本目录运行 \(\texttt{python3 -IB check.py --lean}\)。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-current187/check.py --lean
~~~

[确定性程序](check.py) 用 Python 3、NumPy、SciPy 和本机 elan。沿用 [DPL 程序](../physical-pulse186/check.py) 的四元数基函数和自由场对照。核对 4,032 个复 Bessel 比、504 个 Haar 积分、288 个外幂乘积、100 组三半真实分母及投影差、108 个条件 Fourier 截断、96 族平面、256 次小管穷举、256 对提升、63 个条件均值恒等式、1,089 个有理 Hessian 费用和 16 个二阶差分。只算有限输入，无生产链或持久输出。[Lean 稿](Audit.lean) 在 4.32.0 缓存上以警告为错，读回 47 条定理的公理依赖，只许三个标准公理。形式部分核对有限和、Riccati 代数、相位费用、三半商 Hessian、截断、积分稳定性及分量费用。解析延拓、算子论、原场和限序均为正文论证，未在 Lean 中证明。
