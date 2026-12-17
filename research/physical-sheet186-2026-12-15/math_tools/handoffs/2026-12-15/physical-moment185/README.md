# 第 185 轮狄拉克　用短段作用差的截断矩检验总作用读号

2026-12-17。式号 DMM。接 [原式 (29)、(54)–(60)](../physical-stride168/INPUT.md)、[B1–3、11–12、17](../physical-bands140/README.md)、[DY1–8、24–29、35–37、103](../physical-energy180/README.md)、[DZ6–10](../physical-thermal181/README.md) 和 [DAC1–4、65–66、73–82、93–99](../physical-action184/README.md)。使用 [CT38–39](../physical-contact176/ISOLATE.md)、[XT6–11](../physical-towers178/README.md) 的单片限制思路，重新在原整圆证明用到的比较。

## 短报告

**只查一份原场，不补半圈。** 记 \(x=\beta S/L^2\)，\(\Delta\) 为两半圆对 \(x\) 的贡献之差，\(Q=E|e_A-E[e_A\mid x]|^2\)，原号数 \(M=X+O(1)\)。每半圈分 \(m\asymp(\log X)^{4/3}\) 段。\(D_i\) 为第 \(i\) 段与对径段的作用份额之差，和 \(x\) 用相同分母。只用 \(N=\lfloor m/2\rfloor\) 对。预给实尺度 \(s>0\) 与 \(h\ge1\)，取
\[
 B_h(s)=E\min\left(1,\sum_{i=0}^{N-1}
                      \min(1,D_i^2/s^2)\,{\bf1}_{|D_i|>h}\right).
\]
记 \(I\) 为内部不交的 \(o(M)\) 段之并，总长至多 \(Ms\)。以下两条任选其一，\(a>0\) 固定。

* 在 \(x\in I\) 且 \(|\Delta|\ge a s\) 上有原概率至少 \(a\)。
* 从 \(I\) 中任意再挖去至多 \(M\) 个总长至多 \(aMs\) 的区间，仍有原概率至少 \(a\)。例如总长恰为 \(Ms\)，在 \(I\) 内到密度下端 \(c_0/(Ms)\) 的一范欠量趋零即可。

则有只依原前件和 \(a\) 的正常数 \(\delta,c,C\)，在充分晚的格上
\[
 \boxed{\quad B_h(s)\le\delta\quad\Longrightarrow\quad
              Q\ge c\exp(-C h^2).\quad}
\]
可按格、按所查的 \(I,s\) 选 \(h\)，不按样本选。没有预设原密度上端、原号集合的形状、作用方差、短段的高阶矩或壳重叠。第二条也允许密度反复降至零。第 7 节保留费用中的段数，对两条给出同一组有限格不等式。若更容易查四阶矩，则
\[
 Q\ge c\exp[-C(1+m E D_0^4/s^2)] .
\]
例如 \(\|D_0\|_4=O(s/\sqrt m)\) 时为 \(c\exp[-C(1+s^2/m)]\)。在 \(s=O((\log X)^{2/3})\) 上已有固定正下端。小的 \(B_h(s)\) 只要求截断在一的原概率积分。

**去条件的一步。** 从 B1、B3 的原热谱，直接把几乎每个给号的整圆律，与在全部 \(2m\) 张切片施同一乘法投影的真实闭路律作总变差比较。后者的每个整段在首根外有一致算子范数收缩，整圈迹的归一化误差为 \(O(X^{-\gamma})\)。不丢掉段间接缝的作用。这个结论和下面的相位上端均不使用 \(B_h(s)\) 小或 \(Q\) 小。记 \(q=\Pr(|\Delta|\le1)\)，则
\[
 \boxed{\quad q\le C X^{-\gamma}+
 C\int_{-1}^1 E\exp\!\left[-c_*\sum_{i<N}(1-\cos(2tD_i))\right]dt .\quad}
\]
DMM37–40 另有不付外加 \(X^{-\gamma}\) 的分号 Fourier 上端。两倍频率来自先正向再反向通过同一段。第 11 节给不能去掉倍频的例子和有稀少大跳的反查。

**只查一个交换位置。** 对 DAC93 的原两根三数，单独交换第 \(i\) 个数，记 \({\cal H}_k=\int\min(dP,k\,dP_i)\)。若某只固定 \(k\) 的 \({\cal H}_k\) 有固定正下端，则对任意预给 \(0<\nu\le2\)，用依 \(\nu\) 预定的分段常数，有
\[
 \boxed{\qquad Q\ge c_\nu
    \exp[-C_\nu(1+(E_\rho|D|^\nu)^{2/\nu})].\qquad}
\]
可只查原短段差的一阶绝对矩。DMM108、110 只需有界截断量。核心是 DMM107 的给号卷积比较，按两处接缝首次回到首向量的位置展开，只对碰到接缝的短串作一范估计。单位置前件下还可只查半圈差的一个高分位数 \(R\)，有 \(Q\ge c\exp[-C(1+R^2/m)]\)，见 DMM115–116。第 10.6 节把截断提前到整份路径上，得到两个方向的半圈差比较 DMM113，不用交换前件。第 11 节构造齐次正转移和统一裸倾斜的一轴对照，\(Q_{\rm model}\to0\) 而 \({\cal H}_1\to16/729\)，没有四维 Wilson 的局域面权。

**角向正谱。** 若 \(\Pr(|\Delta|\ge s)\gtrsim1\) 或 \(m E\min(1,D^2/s^2)\gtrsim1\)，\(s\ge1\)，则单根总角亏损与真七批亏损在 \((0,C m^2/(s^2 L^2)]\) 各有至少 \(c m^4\) 维，同一批格胞读数投影后的最小奇异值仍有统一正下端，见 DMM78。上述单位置下端沿 \(Q\to0\) 可取 \(s=\sqrt{m\log(1/Q)}\)。

未在原 Wilson 历史上证明所需的截断矩与同一尺度的任一条质量条件，也未证明单次交换重叠的固定下端。原号七批在 \(m_A\) 的剩余相关也未上控。普通 S1 无界支、零标记堆积、极慢支仍待排，尚无单尺度 32 或物理质量隙。

## 1　原史和实际分段

指定相、原热尾、完整 Gauss 迹、首根一份、动量、通量、整数重数、共同四体积减法均保留。先定有限物理前缀、几何、精度与所需整步，在充分晚的参考外盒取相容充分细格，再扩外盒，最后增物理层。首根归零的 \(K_j\) 在空间 \(u_j(4,8,32)\)，\(u_j=2^j u_0\)。工作方盒按 DY1–4 取 \(c=\log[K_{\rm box}(1)/K_{\rm box}(2)]\)，\(0\le c\le C\)，其中 \(K_{\rm box}\) 为此盒首根归零的热迹。
\[
 \begin{gathered}
 X=K_j(1)^2/K_j(2)\to\infty,\qquad
 X[K_j(1)K_j(3)/K_j(2)^2-1]=O(1),\quad \ell=\log X,\\
 La_{\rm lat}=16u_j,\qquad 8\mid L,\qquad V=L^4,\qquad
 L\ge X^4,\qquad \beta\to\infty,\quad\beta=O(\log L).
 \end{gathered}\tag{DMM1}
\]
原正边单位四元数概率 Haar，反向取逆，基本 \(SU(2)\) 的实部是半迹，每张正向面一次。\(Y_t\) 用该步跨时面整份，两端空间面各半，全都乘 \(\beta/L^2\)。对格步 \(z,d\) 定义
\[
 \begin{gathered}
 S=\sum_p(1-\Re U_p),\qquad d\rho=Z_{\rm W}^{-1}e^{-\beta S}dU,\qquad
 x=\beta S/L^2=\sum_tY_t,\qquad
 U_d(z)=\sum_{i=0}^{d-1}Y_{z+i},\\
 D_d(z)=U_d(z)-U_d(z+L/2),\qquad z_0=-L/4,\qquad
 \Delta=D_{L/2}(z_0).
 \end{gathered}\tag{DMM2}
\]
下标 \(d\) 带实参 \(z\) 时为步数。取固定充分小的 \(\kappa>0\)，置
\[
 \begin{gathered}
 m=\lfloor\kappa\ell^{4/3}\rfloor,\quad N=\lfloor m/2\rfloor,\quad
 b=\lfloor L/(2m)\rfloor,\quad r=L/2-mb,\quad b'=b+r,\\
 D_i=D_b(z_0+ib)\quad(0\le i<N),\qquad D=D_0,\qquad D'=D_{b'}(z_0+(m-1)b).
 \end{gathered}\tag{DMM3}
\]
每半圈是 \(m-1\) 段长 \(b\) 和末段长 \(b'\)。\(0\le r<m\)，最终 \(3r\le b\) 且 \(r<b/2\)。\(m\) 由本层既定 \(X\) 选，整步按本格向下取。绝不要求 \(2m\mid L\)。本文核心使用 B1 的实际短时热迹至固定大倍 \(\ell^{-1/3}\)，更短仅用同谱的正实幂作算子比较以及实际整步的核正性。

取 B11 的对称两片号 \(A=a(Z_{-L/8},Z_{L/8})\)，其中 \(Z\) 为完整切向片。\(l(x)\) 为给 \(x\) 的原后验众数，同票取小，空处可测补值。沿用
\[
 \begin{gathered}
 M=X+O(1),\quad p_j=\Pr(A=j)\in[3/(4M),5/(4M)],\quad
 \sum_j(Mp_j-1)^2\le C,\quad p_{\max}=\max_jp_j,\\
 Q=1-E|E[e_A\mid x]|^2,\qquad
 \delta_x=\Pr(l(x)\ne A)\le Q\le2\delta_x,\qquad
 T=\log(1/Q)\le C(1+V/M^2).
 \end{gathered}\tag{DMM4}
\]
末项含 \(Q>0\) 由 DY103。DY7 的原七批接口是
\[
 \begin{aligned}
 K&=Q_0Q_1Q_2Q_3Q_2Q_1Q_0,\quad
 C_h(n)=\langle e_A,K^n e_A\rangle-\|E[e_A\mid x]\|^2,\\
 &0\le Q-C_h(n)\le C(1-\Gamma_n)\qquad(n\ge1).
 \end{aligned}\tag{DMM5}
\]
只有这里 \(C_h\) 的下标指原硬号。单根投影给外部与六钉内积。原式 (29) 的同两份原场、预定中央整色中**每一对同名边分别**保两根六钉内积之和、原序减换序均不变。\(m_A\) 是辅助 \(e^{-v{\cal D}_\rho^*{\cal D}}\)、\({\cal D}=\beta^{-1/2}\nabla\) 的平稳首末异号率首次达 \(1/4\) 的正整数。下文任何 \(Q\) 的固定下端加 \(C_h(m_A)=o(1)\) 才由此给固定下降。

## 2　给号的整圆可以施加许多同一只片限制

### 2.1　从一个短时和四分之一圆得到限制

\(W_t=e^{ct}(T_{\rm W}/\xi_0)^{tL}\) 是 DY3 原传递，\(T_{\rm W}\) 为一步，\(\xi_0\) 为其首根。谱指数 \(\lambda\le c\)，零根按窗外，\(X_c=\operatorname{Tr}W_1=X+O(1)\)。片空间可用全部 Haar 二范，传递已含 Gauss。写 \(P={\bf1}_{\lambda\ge-1}\)。固定大常数 \(K_0\)，取 \(d=\lceil K_0 L\ell^{-1/3}\rceil/L\)。由 B1 及其热尾，取 \(K_0\) 充分大，
\[
 \begin{gathered}
 \|W_t\|\le e^{ct},\qquad \operatorname{Tr} W_t\le C_t X
 \quad(t\text{ 有固定正下端且至多二}),\\
 \|W_d-W_{1/4}\|_{\rm HS}^2+
        \sum_{\lambda<-1}e^{d\lambda}\le C X^{1/32},\qquad
 \sum_{\lambda\ge-1}\lambda^2\le C .
 \end{gathered}\tag{DMM6}
\]
尾和也可用 \(\operatorname{Tr}W_d-X\)、\(P\) 的秩和 \(\sum_P\lambda=O(1)\) 得。下文 \(X^{-c_1}\) 或 \(X^{-\gamma}\) 中的小正指数可有限次调小，与裸格无关。

令 \(H_j=W_{1/4}\circ{\bf1}_{a=j}\)，\(H'_j=W_d\circ{\bf1}_{a=j}\)，均为核逐点乘。按 B2–3、B11 或 DY10，除 \(O(1)\) 个号外可取 \(H_j\) 的单位非负主向量 \(f_j\) 与投影 \(P_j=f_jf_j^*\)，有
\[
 \sum_j\left(\|H_j-P_j\|_{\rm HS}^2+
       \|(1-P)H_j\|_{\rm HS}^2\right)\le C,\quad
 \left\|\sum_j H_j^2\right\|\le C,\qquad
 \sum_j\|H'_j-H_j\|_{\rm HS}^2\le C X^{1/32}.
 \tag{DMM7}
\]
前两项按上述好号求和，末项用逐点分割。因 \(\sum P_j\preceq 2\sum H_j^2+2\sum(P_j-H_j)^2\) 有统一算子界，DMM6 还给
\[
 \sum_j\sup_{0\le t\le1}\|(W_t-I)f_j\|^2\le C .
 \tag{DMM8}
\]
在 \(P\) 内先用 \(\sup_t|e^{t\lambda}-1|\le C|\lambda|\) 再求和，外用 \(\sum_j\|(1-P)f_j\|^2\le C\)。这里只比较谱乘子。

在全部 \(2m\) 张分段端片的时刻 \(z\)，用起点 \(z\) 和 \(z+L/2\) 的两只四分之一圆 B11 号。对每只所用平移，\(\sum_j X\Pr({\bf1}_{A=j}\ne {\bf1}_{A_{\rm shift}=j})\le C\)。给每号把这些数、DMM7–8 的平方项和 \((Mp_j-1)^2\) 相加，删去超过 \(X^{-1/4}\) 的号。连同例外只删 \(O(X^{1/3})\) 个，记余下为 \({\cal J}\)。以下在每一余号上一致，暂略号下标。写 \(\eta=X^{-1/8}\)，有
\[
 \|H-P_j\|_{\rm HS}+\|H'-P_j\|_{\rm HS}+
 \sup_t\|(W_t-I)f\|+|X_c p_j-1|\le C\eta .
 \tag{DMM9}
\]

置 \(D_{\rm fail}=W_d-H'\)，核逐点非负且对称，\(\|D_{\rm fail}f\|\le C\eta\)。用乘法投影
\[
 R={\bf1}_{\{f>0,\ D_{\rm fail}f\le\sqrt\eta f\}},\quad
 \|(1-R)f\|\le C\sqrt\eta,\qquad \|R D_{\rm fail} R\|\le\sqrt\eta .
 \tag{DMM10}
\]
末项依 CT38，在两端用 \(2|z(x)z(y)|\le |z(x)|^2 f(y)/f(x)+|z(y)|^2f(x)/f(y)\) 后积分。没有假设失败核半正定。在 \(Rz=z,\ z\perp f,\ \|z\|=1\) 上，\(\langle z,W_d z\rangle\le 2\sqrt\eta\) 最终成立。同谱幂的凹性给
\[
 0\le\langle z,W_t z\rangle\le(2\sqrt\eta)^{t/d}\le 1/32
 \qquad ((b-r)/L\le t\le b'/L).
 \tag{DMM11}
\]
确实 \((b-r)/L\ge1/(4m)\)，\(d\le2K_0\ell^{-1/3}\)，\(\log(1/(2\sqrt\eta))\ge\ell/32\)。先取 \(K_0\)，再取 \(\kappa\) 小使 \(1/(256K_0\kappa)>\log32\)。区间最终在 \(0<t<d\)。不会在 \(1/m\) 上索取新的迹上端。

### 2.2　整圆归一化

写 \(K_b=R W_{b/L}R,\ K'=R W_{b'/L}R\)。DMM11 是在 \(R\) 内垂直于 \(Rf\) 的余维一界。用 \(Rf/\|Rf\|\) 试算，DMM9–10 给残差 \(O(\sqrt\eta)\)。所以 \(K_b\) 有非负单位首向量 \(u\)，首根 \(\lambda_b\)，
\[
 |\lambda_b-1|+\|u-f\|+\|(K'-I)u\|\le C\sqrt\eta,\quad
 K_0^\flat=K_b/\lambda_b,\quad P_u=uu^*,\quad
 0\preceq K_0^\flat-P_u\preceq\tfrac14(I-P_u).
 \tag{DMM12}
\]
这是谱分解后在次空间以距一的间隔除残差，定向用非负性。原核严格正，\(u>0\) 于 \(R\) 的支撑几乎处处。将 \(K_0^\flat\) 视为片算子，\(\|\cdot\|\) 为算子范数。对任一固定 \(c_2>0\)，\(c_2 m\le l\le 2m\) 时
\[
 \|(K_0^\flat)^l-P_u\|_1
 \le 4^{-\lfloor l/2\rfloor}\lambda_b^{-\lceil l/2\rceil}
           \operatorname{Tr}W_{\lceil l/2\rceil b/L}
 \le C_{c_2} X\,4^{-\lfloor l/2\rfloor}.
 \tag{DMM13}
\]
这里一范为迹范数，压缩正算子的各根不增，或对原正核插入 \(R\le1\) 比较迹。末项比任意固定 \(X\) 负幂还小，这是 \(m/\ell\to\infty\) 的用途之一。于是所有切片落在 \(R\) 的事件 \({\cal R}_j\) 有
\[
 X_c\Pr({\cal R}_j)=\operatorname{Tr}[(K_b^{m-1}K')^2]
                         =1+O(m\sqrt\eta).
 \tag{DMM14}
\]
迹中平方指整个乘积的平方。DMM13 后主项为 \(\lambda_b^{2m-2}\langle u,K'u\rangle^2\)。

还须证明与原号重合。在任一所检切片 \(z\) 起的两只对面四分之一圆施同号 \(j\)，再在 \(z\) 插入 \(1-R\)，未归一质量为
\[
 \operatorname{Tr}[(1-R)H W_{1/4} H W_{1/4}]
      =\langle f,W_{1/4} f\rangle\langle f,W_{1/4}(1-R) f\rangle
                     +O(\eta)\le C\sqrt\eta .
 \tag{DMM15}
\]
每换一只 \(H\)，用另一只有界 HS 范数付第二个因子。按 DMM9 前的逐号校验，这两票与 \(A\) 的差只付 \(O(\eta^2)\) 未归一质量。对 \(2m\) 处求并，再用 DMM14 和 \(X_c p_j=1+O(\eta)\)，得
\[
 \boxed{\quad \nu_j={\cal L}_\rho(\,\cdot\mid{\cal R}_j),\qquad
 \sup_{j\in{\cal J}}{\rm TV}\big(\nu_j,{\cal L}_\rho(\,\cdot\mid A=j)\big)
                   \le C m\sqrt\eta\le C X^{-\gamma} .\quad}
 \tag{DMM16}
\]
例如可取 \(\gamma=1/32\)。\(R\) 可随号改变，无需这些集合在片空间构成分割。对四分之一圆的换号只用在 DMM15，整圈各段在 DMM14、16 中都完整保留。

## 3　对径的两列真段和截断后的总费用

### 3.1　原律中可以同时读很长的两列

给余号 \(j\)，用 \(u\) 变换 \(K_0^\flat\) 得平稳转移 \(P_*\)，平稳片律 \(\pi\)，并保留每步真实桥内的作用份额 \(U\)。即以 \(K_b(dx,dy,dU)\) 表示含左右片底测度的原插入，写
\[
 \pi(dx)=u(x)^2dx,\qquad
  \pi(dx)P_*(x,dy,dU)=u(x)K_b(dx,dy,dU)u(y)/\lambda_b .
 \tag{DMM17}
\]
只有本节及相位估计用 \(x,y\) 也记端片。右端关于 \(x,y\) 交换对称并保持 \(U\)，因为原步两端空间面各半、时间反射取逆。\(P_*\) 对片函数在常数正交补上的范数至多 \(1/4\)。用 \(\mu_j\) 表示一段 \(U\) 的概率律，用 \(U,\widetilde U\) 表示独立的这两份量，\(d_*=U-\widetilde U\)。全都按 DMM2 的分母。

给 \(A=j\) 后，每半圈最初 \(N\) 段构成的两列，连每列各自所有分段点和桥内记录，它们的联合律到**两条独立的 DMM17 平稳长度 \(N\) 路径**的 TV 至多
\[
                         C X^{-\gamma}.
 \tag{DMM18}
\]
证明先用 DMM16。两列之间的两处连接核各为 \((K_0^\flat)^{m-1-N}K'\)，总标量归一化时消去。按 DMM12–13，每处在 HS 范数下到 \(P_u\) 的距离为 \(O(\sqrt\eta)\)。任一联合事件允许跨越两列。换连接核时，对它的核差逐点取绝对值，HS 范数不变。另一处连接核的 HS 范数有界，两列真记录先积尽，各只付 \(\|(K_0^\flat)^N\|=1\)。换完得两个 \(P_u\) 断开后的平稳乘积。分母同样比较，即得 DMM18。特别没有将一列内部的 \(N\) 段当成独立。把末段单独留出，或将任一连续的 \(l\le (3/2)m\) 只标准段组成一列且余弧含长标准段时，若连接核两边都能留固定比例 \(m\) 的标准段，同一证明给一列平稳比较。以下只需上述两列，以及把一个半圈的 \(m-1\) 只标准段分成两段各比较一次。对后一用法，只要所留列余弧含一段长 \(\gtrsim m\) 的标准段即可，DMM13 在迹范数下使之近 \(P_u\)，余下的有限个长段或 \(K'\) 作用在 \(u\) 上只差 \(O(\sqrt\eta)\)。遇任意记录事件时将该列的插入核保留在算子范数中，逐点受 \((K_0^\flat)^l\) 支配。

### 3.2　先加后截到一

任取 \(0\le F\le1\)。在 DMM18 的独立两列上令 \(F_i=F(U_i-\widetilde U_i)\)，\(\mu=E F(d_*)\)。两条独立链的乘积转移在常数正交补上范数仍至多 \(1/4\)，由常数方向和正交补分解即可。若 \(i<l\)，在第一段的末片与第二段的首片作条件期望，中心化后的二范至多 \(\sqrt\mu\)，中间有 \(l-i-1\) 步。故
\[
 \begin{gathered}
 |\operatorname{Cov}(F_i,F_l)|\le 4^{-(l-i-1)}\mu,\qquad
 J=\sum_{i<N} F_i,\quad v=N\mu,\qquad E J^2\le v^2+4v,\\
 \frac{v}{5+v}\le E\min(1,J)\le\min(1,v).
 \end{gathered}\tag{DMM19}
\]
下端用 \((EJ)^2\le E\min(1,J)\ E(J+J^2)\)，零情形单列。对任一单列中心化实读数 \(Y(U_i)\)，同一证明给
\(\operatorname{Var}(\sum_{i<l}Y(U_i))\le4l E Y^2\)，只需有限二阶矩。

取 \(s>0,h\ge1\)，以下允许随物理层和格改变。置
\[
 \begin{aligned}
 F_{h,s}(d)&=\min(1,d^2/s^2){\bf1}_{|d|>h},&
 B_h(s)&=E_\rho\min(1,\sum_{i<N}F_{h,s}(D_i)),\\
 e_j&=m E_{\mu_j^{\otimes 2}}F_{h,s}(d_*),&
 r_j^2&=m E_{\mu_j^{\otimes 2}}d_*^2{\bf1}_{|d_*|\le h},\\
 J_h&=\sum_{i<N}D_i^2{\bf1}_{|D_i|\le h}.
 \end{aligned}\tag{DMM20}
\]
\(e_j\) 只在本轮表示一只实数。DMM18–19 及 \(N\ge m/3\) 给
\[
 \boxed{\quad \sum_{j\in{\cal J}}p_j\min(1,e_j)
        \le 16 B_h(s)+C X^{-\gamma},\qquad
 B_h(s)\le N E_\rho F_{h,s}(D).\quad}
 \tag{DMM21}
\]
确实 \(v\ge e_j/3\)，\(v/(5+v)\ge\min(1,e_j)/16\)。这使少数号上任意多的大值只按该号概率收费。另有
\[
 E_\rho[\min(1,D^2/s^2)]\le h^2/s^2+B_h(s),\qquad
 \Pr_\rho(J_h\ge u^2\mid A=j)\le r_j^2/u^2+C X^{-\gamma}
                       \quad(u>0,\ j\in{\cal J}).
 \tag{DMM22}
\]
第一式只用一对实际段，第二式先用 TV 比较事件，再用 DMM17 的二阶量。

### 3.3　一个有界的短段矩

取 \(w_j\) 为 \(\mu_j\) 的中位数，\([z]_{-s}^s=\min(s,\max(-s,z))\)，
\(U^o=w_j+[U-w_j]_{-s}^s,\ a_j=E_{\mu_j}U^o\)。在 \(s\ge h\) 时
\[
 m\Pr_{\mu_j}(U^o\ne U)\le2e_j,\qquad
 m E_{\mu_j}(U^o-a_j)^2\le 2r_j^2+2s^2 e_j .
 \tag{DMM23}
\]
给 \(U\) 后 \(\widetilde U\) 有至少一半机会落在中位数另一边或等于中位数，这时 \(|d_*|\ge|U-w_j|\)。用超过 \(s\) 的事件及截到 \(s^2\) 的平方各算一次。下面不会以总变差小为由转移一个无界矩。

## 4　复相位的两步收缩

### 4.1　不能略过两倍频率

仍在 DMM17 上。对复列定义
\[
 C(t)v(x)=E[e^{itU}v(Y)\mid X_0=x],\qquad
 \Psi(t)=1-|E e^{itU}|^2=E[1-\cos(t d_*)].
 \tag{DMM24}
\]
\(X_0,Y\) 是相邻片。\(C(t)\) 为二范收缩，且 \(|C(t)v|\le P_*|v|\)。固定单位向量 \(v\)，令 \(g=C(t)v,\ k=C(t)g,\ \epsilon=1-\|k\|^2\)。由条件正交投影及反射
\[
 \begin{aligned}
 E|e^{itU}v(Y)-g(X_0)|^2&=1-\|g\|^2,\\
 E|e^{itU}g(X_0)-k(Y)|^2&=\|g\|^2-\|k\|^2,\\
 E|e^{2itU}v(Y)-k(Y)|^2&\le2\epsilon .
 \end{aligned}\tag{DMM25}
\]
第二行特意反向使用原段。令 \(q_0=1/4\)，由 \(1-\epsilon\le\|P_*|v|\|^2\le q_0^2+(1-q_0^2)(E|v|)^2\)，有
\[
 E(|v|-1)^2\le 2\epsilon/(1-q_0^2).
 \tag{DMM26}
\]
令 \(\omega=v/|v|\)，零处取一，\(H=k\bar\omega\)。DMM25–26 给
\[
 E|e^{2itU}-H(Y)|^2\le 10\epsilon,\quad
 E|H(X_0)-H(Y)|^2\le40\epsilon,\quad
 E|H-EH|^2\le40\epsilon .
 \tag{DMM27}
\]
第二项再用反射，第三项用左边的平方差等于 \(2\langle H,(I-P_*)H\rangle\)。取常数 \(EH\) 比较，得 \(\Psi(2t)\le100\epsilon\)。于是
\[
 \boxed{\qquad \|C(t)^2\|\le e^{-\Psi(2t)/200}\quad(t\in\mathbb R).\qquad}
 \tag{DMM28}
\]
此处没有对 \(U\) 的偏度、均值或大值作任何限制。单段本身可能把端片相位精确保留下来。

### 4.2　整圈的两种相位

在给号模型 \(\nu_j\) 上写 \(\Psi_j\)。整圈所有标准段都乘相位，在第二半允许统一换号，末段也相应取相位。标准段的插入在 \(u\) 变换下等于 \(\lambda_b C(\pm t)\)。截出一列 \(N\) 只连续标准段，按 DMM28 付算子范数。两处另留各至少 \(m/8\) 只连续标准段，用它们的 HS 范数，其余用算子范数。因核模逐点受无相位的核支配，连续 \(l\) 段的 HS 范数至多 \(\|K_b^l\|_{\rm HS}=O(1)\) 对 \(l\ge m/8,\ l\le 2m\) 成立，由 DMM13。分母用 DMM14。固定 \(c_*=1/2000\) 足够小，有
\[
 \max\{|E_{\nu_j}e^{itx}|,|E_{\nu_j}e^{it\Delta}|\}
                         \le C e^{-c_* m\Psi_j(2t)} .
 \tag{DMM29}
\]
这里留 HS 的段数都可从第二半的标准段中取。核模支配用的是逐段真实桥，没有假设复传递半正定。

DMM18 使每只 \(1-\cos(2tD_i)\) 在给号 \(j\) 后均值与 \(\Psi_j(2t)\) 相差 \(O(X^{-\gamma})\)，一致于所有频率。将这一项放进指数，\(m X^{-\gamma}=o(1)\)。用 Jensen 得
\[
 \begin{aligned}
 {\cal E}(t)&=E_\rho\exp[-c_*\sum_{i<N}(1-\cos(2tD_i))],\\
 \sum_{j\in{\cal J}}p_j
 \max\{|E_{\nu_j}e^{itx}|,|E_{\nu_j}e^{it\Delta}|\}
 &\le C{\cal E}(t),\\
 0\le\Phi(t)=E_\rho e^{it\Delta}&\le C{\cal E}(t)+C X^{-\gamma},\qquad
 q\le C\left(\int_{-1}^1{\cal E}(t)\,dt+X^{-\gamma}\right).
 \end{aligned}\tag{DMM30}
\]
在第二行先把 \(m\) 降为 \(N\)，条件化后指数内为各项均值的负和。第三行用 DMM16 还原真条件律并补删号，\(\Phi\ge0\) 来自 DAC3 的半圈反射。末项由 DAC31 的三角窗，积分下端用 \(|\Delta|\le1\)。只有第三行重新把误差加在频率积分外面。

## 5　整步余数只付有界费用

本节证明完全由原场给出的
\[
 E_\rho\min(1,(D'/s)^2)
          \le C E_\rho\min(1,(D/s)^2)+C X^{-\gamma}
                                  \qquad(s>0).
 \tag{DMM31}
\]
\(r=0\) 时由平移立即成立。以下 \(0<r<b/2\)，令 \(v=r/L,\ t=b/L\)。对任意关于两端对调反射不变、模至多一的复标量 \(F\) 读长 \(r\) 的一段，记 \(K_F\) 为 \(W_v\) 的真实插入，核在两端交换下对称。记 \(C_F(z)=E[F_0\overline{F_{zL}}]\)，只用实际步。固定实正交谱基，\(v\le z\le1/2\)，有
\[
 C_F(z)=X_c^{-1}\sum_{i,l}|(K_F)_{il}|^2
                e^{(z-v)\lambda_i+(1-z-v)\lambda_l}.
 \tag{DMM32}
\]
零根的零次幂取一。端点相接也只共用一张片。有限格核为 HS，\(\|K_F\|\le e^{cv}\) 由逐点支配。取 \(\lambda_i\ge\lambda_l\) 的不等根，交替顺序合并，记 \(d_*'=\lambda_i-\lambda_l\)。该对在 \(X_c[C_F(v)-C_F(z)]\) 中的系数为
\[
 |(K_F)_{il}|^2 e^{(1-2v)\lambda_i}
       (1-e^{-(z-v)d_*'})(1-e^{-(1-z-v)d_*'}).
 \tag{DMM33}
\]
零根可取限。故 \(C_F\) 实且在这段非增，后一点由两指数之和随两自变量接近而减小。若 \(d_*'\ge1/(t-v)\)，在 \(z=t\) 时两因子均至少 \(1-e^{-1}\)，足以控制 \(z=1/2\)。

余下的慢对总计 \(O(X^{-\gamma})\)，说的是除以 \(X_c\) 后的差。细核如下。若两根均在 \(\lambda\ge-1\)，用 \((d_*')^2\le2\lambda_i^2+2\lambda_l^2\)，DMM6 及每行每列平方和有界。若 \(\lambda_i<-10\ell\)，用 \(e^{(1-2v)\lambda_i}\le X^{-3}e^{\lambda_i/2}\) 和半周热迹。所余对至少有一根在 \([-10\ell-1/(t-v),-1)\)。其数由 DMM6 不超过
\[
 C X^{1/32}\exp\{d(10\ell+1/(t-v))\}\le C X^{1/3}.
 \tag{DMM34}
\]
因 \(d\le2K_0\ell^{-1/3},\ 1/(t-v)\le4m\)，选 DMM11 的 \(\kappa\) 时可同时要求 \(8K_0\kappa<1/8\)。按该根的行或列平方和支付。零根不在最后的慢对中。添上共同的 \(C_F(0)-C_F(v)\ge0\)，得到
\[
 E|F_0-F_{L/2}|^2\le C E|F_0-F_b|^2+C X^{-\gamma}.
 \tag{DMM35}
\]
固定 \(w\) 取 \(F_z=e^{iw U_r(z)}\)。恒等式
\(U_r(0)-U_r(b)=U_b(0)-U_b(r)\)
使右边变成长 \(b\) 的插入在间距 \(r\) 的平方差。虽有重叠，却可在 \(L/2\) 处插入同一个长 \(b\) 的相位。所需间距 \(L/2,L/2-r\) 均至少 \(b\)，DMM32–33 的非增性给平方差上端 \(4E|1-e^{iwD}|^2\)。再用 \(D_{b'}(0)=D_b(0)+D_r(b)\) 及平移，有
\[
 E|1-e^{iw D'}|^2\le C E|1-e^{iw D}|^2+C X^{-\gamma},\qquad
 \int_0^1|1-e^{iuz}|^2du\asymp\min(1,z^2).
 \tag{DMM36}
\]
后式在 \(|z|\le 2\) 用正弦在 \([0,1]\) 的弦下端，外用 \(2-2\sin z/z\)。取 \(w=u/s\) 积分得 DMM31。此处不必从某个无界二阶差先扣除巨大的真空均值。

## 6　低频上端和同一原号的解析密度

### 6.1　接回 DAC73–82

设 \(G\) 为任意概率密度，Fourier 变换可积，\(\widehat G(t)=\int e^{-itx}G(x)\,dx\)。加独立噪声 \(Z_G\) 后记删号为零的分号次密度 \(f_j=p_j(\nu_j^x*G)\)，这里 \(\nu_j^x\) 是 DMM16 的 \(x\) 边缘。由 DMM30，在任何一格均有
\[
 \sum_j\|f_j\|_{\cal A}
  =\frac1{2\pi}\sum_j\int|\widehat f_j(t)|\,dt
  \le C\int |\widehat G(t)|{\cal E}(t)\,dt .
 \tag{DMM37}
\]
令 \(E_j=l^{-1}(j)\)，\(p\) 为 \(x\) 的真实密度。由 DMM16、删号质量和 DAC65–66 的原时间边倾斜，
\[
 \begin{aligned}
 \sum_j\|f_j-(p*G){\bf1}_{E_j}\|_1
 &\le C X^{-\gamma}+2\Pr(l(x+Z_G)\ne A),\\
 \sup_{|v|\le c_3\sqrt T}\Pr(l(x+v)\ne A)&\le C e^{-c_4 T}.
 \end{aligned}\tag{DMM38}
\]
第二式取 \(T\) 足够大，\(c_3>0\) 固定充分小。这里只用原场独立时间边留下的固定宽噪声，见 DAC65–66。给位置的上确界没有移入错号事件。

取 DAC73 的 \(I,p_0,a,c_0,W,\varepsilon\)，段数 \(k\le c_5 M\)，\(c_5>0\) 只依固定参数且充分小。允许 \(W\) 仅为总长上端。沿 \(Q+\varepsilon\to0\)，记 \(r_*=c_3\sqrt T\)，\(u_*=\Pr(|Z_G|>r_*)\)。每段自两端内缩 \(r_*\)，用 \(p_0*G\) 为新拟合，\(p_0\) 先在 \(I\) 外改为 \(p\)。当 \(u_*\le1/4\)，新段上的密度下端为 \(3c_0/(4W)\)。原段内缩 \(2r_*\) 的所余拟合质量至少 \(a/2\)，因端部至多 \(2k\) 段总长 \(4kr_*\)，由 DY37 取同半径 \(r_*\)（必要时先减小 \(c_3\)）至多失 \(Ck/M+o(1)\)。故新拟合总质量至少 \(a/4\)。DMM37–38 及 DAC74–75 第一式给
\[
 \boxed{\quad \varepsilon+X^{-\gamma}+e^{-c_4 T}+u_*
      \ \ge\ c\exp\!\left[-C\frac WM
                     \int|\widehat G(t)|{\cal E}(t)\,dt\right].\quad}
 \tag{DMM39}
\]
总变差换回原号只在左边付一次，未乘 \(W/M\)。可用 \(G\) 为半宽 \(h\) 的三角密度，\(0<h\le r_*\)，此时 \(u_*=0\)，\(\widehat G(t)=\operatorname{sinc}^2(ht/2)\)。

也可取 \(h\ge1,\ h=o(\sqrt T)\)，\(d_1=\lfloor r_*/(8h)\rfloor\)，用正比于 \(\operatorname{sinc}^{2d_1}(v/(2d_1h))\) 的密度，\(\operatorname{sinc}(v)=\sin(v)/v\)，零处取一。频谱支撑在 \([-1/h,1/h]\)，由均匀分布卷积。归一分母在 \(|v|\le h\) 的贡献至少 \(c h\)，在 \(|v|>r_*\) 用 \((2d_1 h/|v|)^{2d_1}\) 积分得 \(u_*\le C e^{-c d_1}\)。从而
\[
 \boxed{\qquad
 \frac W M\int_{-1/h}^{1/h}{\cal E}(t)\,dt\ \gtrsim\
       \min\{\log(1/\varepsilon),\ell,\sqrt T/h\}.\qquad}
 \tag{DMM40}
\]
零误差省去对应项。若用三角密度，左边改为 DMM39 的全频加权积分乘 \(W/M\)，右边最后一项可用 \(T\)。DMM40 只给必要条件，未将经验相位相加的指数与整半圈特征函数取等号。

### 6.2　在每一个宽号上保留解析性

以下不用 DAC73。选固定形式的独立噪声
\[
 G_h(v)=\frac{4h}{\pi v^2}\,[1-\cos(v/(4h))],
 \qquad \widehat G_h(t)=(1-4h|t|)_+,\qquad
 \Pr(|Z_{G_h}|>R h)\le C/R .
 \tag{DMM41}
\]
零点取连续值，公式由三角函数的反演。取 \(h\ge1\)，沿 \(T/h^2\to\infty\)，由 DMM38，若 \(\widetilde x=x+Z_{G_h}\)，
\[
 \sum_{j\in{\cal J}}p_j\Pr_{\nu_j}(l(\widetilde x)\ne j)=o(1).
 \tag{DMM42}
\]
反演的密度现在各自归一。对 \(r_j>0\) 及任意中心 \(c_j\)，令 \(F_j\) 为给 \(\nu_j\) 后 \((\widetilde x-c_j)/r_j\) 的密度。在 \(|t|\le 1/(4h)\)，DMM20 及 \(1-\cos v\ge v^2/4\) 于 \(|v|\le1\) 给 \(m\Psi_j(2t)\ge r_j^2 t^2\)。由 DMM29 有
\[
 \boxed{\quad |\widehat F_j(\xi)|\le C e^{-c_*\xi^2},\qquad
 \|F_j\|_\infty\le C,\qquad
 \|F_j^{(d)}\|_\infty\le C(C\sqrt d)^d\quad(d\ge1).\quad}
 \tag{DMM43}
\]
即使 \(r_j\) 很大，频窗外仍有 DMM41 的严格截断。导数用反演，先在半个高斯上取 \(|\xi|^d\) 的上确界。实轴上有整延拓，但未宣称 \(F_j\) 就是某一只高斯密度。这里的解析性来自真实带核的谱隙、反射和固定形式的附加噪声。

给定 \(R\ge1,\ 0<\tau<1\)。若 \(\int_{-R}^R F_j\ge\tau\)，那么对任何 \([-R,R]\) 内长测度至少 \(\tau\) 的可测集 \(E\) 都有
\[
                         \int_E F_j\ge c(R,\tau)>0 .
 \tag{DMM44}
\]
给出初等定量证明。设积分为 \(u_0\)，从 \(E\) 中保留 \(F_j\le2u_0/\tau\) 的部分，长度至少 \(\tau/2\)（零积分时保留零点）。贪取 \(d\) 个间距至少 \(\tau/(8d)\) 的点，每次删去两侧该距离。用这 \(d\) 点在 \([-R,R]\) 内作 Lagrange 插值，余项由重复 Rolle 定理，故
\[
 \sup_{[-R,R]}F_j\le
 \frac{2d u_0}{\tau}(16Rd/\tau)^{d-1}
              + C(C\sqrt d)^d(2R)^d/d! .
 \tag{DMM45}
\]
固定充分大的 \(d\) 使第二项小于 \(\tau/(4R)\)，因为 \(d!\ge(d/e)^d\)。左边至少 \(\tau/(2R)\)，得 DMM44。因而一只号只要在中心有固定质量，且自己几乎能被读对，它在任意固定倍的中心区间中漏掉的长度占比就趋零。此步允许号集碎裂。

### 6.3　宽度相差任意大的号不能在一段内反复出现

令 \(I\) 为 \(k\) 个内部不交有界区间之并，\(k=O(M)\)，\(|I|\le Ms\)，\(s>0\)。固定 \(\alpha>0\)、\(R_0\ge1\)，取任意一批余号 \(r_j\ge\alpha s\)，记为 \({\cal B}\)。在 DMM42 条件下
\[
 \boxed{\ \sum_{j\in{\cal B}}p_j
 \Pr_{\nu_j}\{\widetilde x\in I,\ |\widetilde x-c_j|\le R_0 r_j\}
                        \le k p_{\max}+o(1).\ }
 \tag{DMM46}
\]
先固定 \(H\ge 2R_0+2\)，再取小 \(\tau<1/(4H)\)。删去中心半径 \(R_0r_j\) 质量小于 \(\tau\) 的号，左边至多失 \(\tau\)。在余下号上用 DMM44，取 \(R=4H+2R_0\)。由 DMM42 只需再删总质量 \(o(1)\)，每个所留号即可满足
\[
 |[c_j-Rr_j,c_j+Rr_j]\setminus E_j|<\tau r_j .
 \tag{DMM47}
\]
计入左边时可限于读对 \(E_j\)，全部错号合计 \(o(1)\)。

看 \(I\) 中一段长 \(w>0\)，只计中心半径 \(R_0r_j\) 碰到本段的号。

* 若 \(r_j<w/H\)，则中心半径 \(Hr_j\) 的区间全落在本段两端各放宽 \(2w\) 的区间中。各号至少占 \(Hr_j\ge H\alpha s\) 的互不相交长度，故至多 \(5w/(H\alpha s)\) 个。
* 若 \(w/H\le r_j\le Hw\)，则 DMM47 的区间含本段，遗漏小于 \(\tau H w<w/4\)。因此至多一号。
* 若 \(r_j>Hw\)，各号密度上端 \(C/r_j\) 只在其 \(E_j\) 上积分。按 \(E_j\) 互斥，合计条件概率至多 \(C/H\)。

对每段相加得
\[
 \sum_{j\in{\cal B}}p_j\Pr_{\nu_j}\{\cdots\}
 \le \tau+o(1)+p_{\max}\big[k+5M/(H\alpha)+C k/H\big].
 \tag{DMM48}
\]
先取所述原限序，后令 \(H\to\infty,\ \tau\to0\)。有界 \(k/M\) 足够。不按宽度分层逐层支付 \(k\)，也未假设每个号只在一段出现。

当 \(h/s\to0\)，DMM46 也可将 \(\widetilde x\) 换成未加噪声的 \(x\)。实际上 \(I\) 每端放宽 \(s\)，中心半径改成 \((R_0+1/\alpha)r_j\)，再付 DMM41 中的 \(O(h/s)\)。合并交叠段后仍至多 \(k\) 段，总长至多 \(Ms+2ks\)，DMM48 的常数改大固定倍即可。此结论按 DMM16 同样适用于给原号 \(A=j\) 的律。


## 7　同一个有界积分给两条判据

### 7.1　在窄号上保留真实半圈差

在 \(\nu_j\) 上只看一对末段，它们与下面的一段概率律的两份独立乘积相差 \(O(X^{-\gamma})\) TV，
\[
 \mu'_j(dU')=\langle u,K'(dU')u\rangle/\langle u,K'u\rangle .
 \tag{DMM49}
\]
理由与 DMM18 相同，两处连接核均为 \((K_0^\flat)^{m-1}\)。令 \(a'_j\) 为 \(\mu'_j\) 的中位数，\(\omega_j=E_{\mu'_j}\min(1,(U'-a'_j)^2/s^2)\)。由中位数另一侧的概率下端、DMM16、22、31，
\[
 \sum_{j\in{\cal J}}p_j\omega_j
       \le 2E_\rho\min(1,(D'/s)^2)+C X^{-\gamma}
       \le C\big[B_h(s)+h^2/s^2+X^{-\gamma}\big].
 \tag{DMM50}
\]
以 \(P_j^\rho\) 表示原律给 \(A=j\)。令
\[
 c_j=2[(m-1)a_j+a'_j],\qquad B=B_h(s).
\]
这里只在 \(s\ge h\) 使用 DMM23。对任何 \(v>0\) 有
\[
 \begin{split}
 P_j^\rho\{\max(|x-c_j|,|\Delta|)>v\}
 \le C\big[X^{-\gamma}+r_j^2/v^2+
             (1+s^2/v^2)(\min(1,e_j)+\omega_j)\big].
 \end{split}\tag{DMM51}
\]
确实每半 \(m-1\) 标准段的和减 \((m-1)a_j\)，先在其单列平稳比较上用 DMM23 删去至少一项被改的事件，再用 DMM19 的单列方差和 Chebyshev，门槛 \(v/4\)。单列比较也可用 DMM18 后的论证直接留全 \(m-1\) 段，余弧为 \(K'(K_0^\flat)^{m-1}K'\)。两只末段各减 \(a'_j\)，事件上端为 \(C(1+s^2/v^2)\omega_j+C X^{-\gamma}\)。四项都不过线则总和、两半差均不过线。\(e_j>1\) 行只用概率至多一。此处没有用给号后两个完整半圈独立。

### 7.2　有限格的读法和逆命题

固定 \(0<a\le1/2\)，在 \(k=O(M)\) 段的 \(I\) 上要求 \(|I|\le Ms\)。定义三只原场概率或其下确界
\[
 \begin{aligned}
 H_\Delta(a)&=\Pr\{x\in I,\ |\Delta|\ge a s\},\\
 H_J(a)&=\Pr\{x\in I,\ J_h\ge a^2 s^2\},\\
 H_{\rm rem}(a)&=\inf_{D_0}\Pr\{x\in I\setminus D_0\},\quad
    D_0\text{ 为至多 }M\text{ 段，总长至多 }aMs .
 \end{aligned}\tag{DMM52}
\]
\(D_0\) 无需含于 \(I\)。所有量用原先验。对任意 \(\epsilon>0\)，有 \(C_a<\infty,\ C_{a,\epsilon}<\infty\)，在充分晚的格上对全部这些确定参数有
\[
 \boxed{\qquad \max(H_\Delta,H_J,H_{\rm rem})
 \le k p_{\max}+C_a B_h(s)+\epsilon
                  +C_{a,\epsilon}\, Q\,\exp(C_{a,\epsilon} h^2).
                 \qquad}\tag{DMM53}
\]
这里 \(k/M\) 可先限一，以上右端在 \(k\ge M\) 已足。最后一项也可用 \(\delta_x\) 替代 \(Q\)，调整常数。证明先按任意 \(T/h^2\to\infty\) 子列推到右侧只留 \(k p_{\max}+C_a B+o(1)\)。

若 \(s/h\) 有界，用 DY36–37 证明中的真条件均值间距，取得
\[
             \Pr(x\in I)\le k p_{\max}+o(1).
 \tag{DMM54}
\]
具体取间距 \(d_0=c_6\sqrt T\)，\(c_6>0\) 固定充分小，删除的外部概率 \(o(1)\)，在同一原联合律下，\(|x-E[x\mid W_\bullet]|>\sqrt{d_0}\) 的联合概率也至多 \(C/d_0\)，\(W_\bullet\) 见 DAC65。余下真号不同的外部均值相距超过 \(d_0\)。见到的号数至多 \(k+(Ms+2k\sqrt{d_0})/d_0=k+o(M)\)，得上式。这里始终对原联合律计费。

余下可取 \(s/h\to\infty\)。对 \(r_j\ge\alpha s\) 的号，固定 \(R_0\ge1/\alpha\) 用 DMM46 后的原律版本。其余偏离中心超过 \(R_0r_j\) 的概率由 DMM51、21、50 支付。随后令 \(R_0\to\infty\)。对每个固定 \(0<\alpha<1\)，
\[
              \Pr(x\in I,\ A\in{\cal J},\ r_A\ge\alpha s)
                       \le k p_{\max}+ C B+o(1).
 \tag{DMM55}
\]
\(C\) 可独立于 \(\alpha\)，因为在 DMM51 上 \(s^2/(R_0r_j)^2\le1\)。这里与下文的 \(o(1)\) 不要求一致于 \(\alpha\)。

在 \(r_j<\alpha s\) 的号中，对 \(H_\Delta\) 使用 DMM51 的 \(v=as/3\)，对 \(H_J\) 使用 DMM22 的 \(u=as\)，对 \(H_{\rm rem}\) 取这些号的中心 \(c_j\) 各自半宽 \(as/2\) 挖去，再用 DMM51。于是三项中的窄号部分分别至多
\[
               C_a\alpha^2+C_a B+o(1).
 \tag{DMM56}
\]
删号总质量 \(o(1)\)。先取原限上极限再令 \(\alpha\to0\)。任意子列可再取前述两种 \(s/h\) 情形之一，故得到所称的子列结论。若 DMM53 不成立，可取格充分晚且 \(C_{a,\epsilon}\to\infty\) 的违反列。左侧至多一，必有 \(T/h^2\to\infty\)，与固定的 \(\epsilon\) 矛盾。这也证明了常数对 \(s,h,I\) 的一致性。没有从给定一个外盒和一个裸格的失败反推同史极限。

### 7.3　只查短段差，或只查一组四次矩

若 \(H_\Delta\) 或 \(H_{\rm rem}\) 至少 \(a\)，且 \(k p_{\max}\le a/4\)，取 DMM53 的 \(\epsilon=a/4\)。足够小的固定 \(\delta>0\) 给
\[
 \boxed{\qquad B_h(s)\le\delta\ \Longrightarrow\
             Q\ge c_a e^{-C_a' h^2}.\qquad}
 \tag{DMM57}
\]
\(H_J\ge a\) 也可以，但该条须在同一 \(h\) 上查。特别给 \(I\) 的总长 \(W=Ms\)，有
\(\int_I (c_0/W-p)_+=o(1)\)，则 \(H_{\rm rem}(a)\ge c_0(1-a)-o(1)\)，可取固定小 \(a\)。若 DAC73 用 \(W\) 作总长上端，以上推论要保留 \(|I|/W\) 的正下端，或直接查 DMM52。DMM39 没有这项限制。单向有界回升的拟合若截后得到的下端所乘长度很小，亦不能把它免费换成 DMM52。

沿前两条质量条件及 \(Q\to0\)，由 DMM57 反向取 \(h=c_7\sqrt T\)，\(c_7>0\) 固定充分小，得
\[
 \begin{gathered}
 E_\rho\min\left(1,\sum_{i<N}\min(1,D_i^2/s^2)
                        {\bf1}_{|D_i|> c_7\sqrt T}\right)>\delta ,\\
 \Pr\{\max_{i<N}|D_i|>c_7\sqrt T\}\ge\delta,\quad
 m E_\rho\min(1,D^2/s^2){\bf1}_{|D|>c_7\sqrt T}\ge\delta .
 \end{gathered}\tag{DMM58}
\]
第一行甚至要求和在某个固定正门槛上有固定正概率。用四阶矩或者任意 \(\nu>0\) 的矩，可直接在 DMM21 取
\[
 B_h(s)\le\frac{m E_\rho |D|^{2+\nu}}{s^2 h^\nu},
 \qquad Q\ge c_{a,\nu}\exp\!\left[
       -C_{a,\nu}\left(1+
               \left(\frac{m E_\rho |D|^{2+\nu}}{s^2}\right)^{2/\nu}\right)\right].
 \tag{DMM59}
\]
第二项用前两条质量条件，令首项上端降到 \(\delta\)，不足一的 \(h\) 改为一。尤其当 \(\|D\|_{2+\nu}=O(s/\sqrt m)\)，
\[
                \boxed{\quad Q\ge c\exp[-C(1+s^2/m)].\quad}
 \tag{DMM60}
\]
若该矩只在少数号上失控，直接检验 DMM57 可免除这些号上无界大值的费用。若密度判据用了随格拟合，常数在所需质量和段数的余量固定后才统一。

本节从未要求某个频率下原 \(x\) 特征函数的模很大。条件分号后先在 DMM29、43 控制每只宽号，末后才用真先验计数，避开不同号的相位抵消。


## 8　从半圈差到四维小盒的同一角向正窗

这一节不要求 \(B_h(s)\) 小。记 \(\psi_s(v)=\min(1,v^2/s^2)\)。固定 \(a_*>0,\ s\ge1\)。以下任一前件足够，
\[
 \Pr(|\Delta|\ge s)\ge a_*,\qquad\text{或}\qquad
             m E_\rho\psi_s(D)\ge a_* .
 \tag{DMM61}
\]
第一个前件给第二个，常数可变。事实上 DMM23 在 \(h=s\) 给 \(e_j+r_j^2/s^2=m E\psi_s(d_*)\)。由 DMM18 求和只需 \(m E_\rho\psi_s(D)+O(m X^{-\gamma})\)。DMM50 的第一项直接接 DMM31，余段也由 \(E_\rho\psi_s(D)\) 支付。DMM51 取 \(v=s/2\) 即得
\[
 \Pr(|\Delta|\ge s)\le C m E_\rho\psi_s(D)+ C m X^{-\gamma}.
 \tag{DMM62}
\]
第 7 节中 \(H_{\rm rem}\ge a\)、\(k p_{\max}\le a/4\) 且 \(Q\to0\) 也由 DMM58 给第二个前件。后者本身不含原号。

### 8.1　硬边切口可以换成一只局部帐篷

继续用 \(Y_t\) 的时间格胞中心 \(t+1/2\)。对整数 \(z\) 置
\[
 \begin{aligned}
 R_z^+&=\sum_{i=0}^{b-1}(1-(i+1/2)/b)\,Y_{z+i},\\
 R_z^-&=\sum_{i=0}^{b-1}(1-(i+1/2)/b)\,Y_{z-1-i},\\
 T_z^b&=R_z^++R_z^-,\qquad U_b(z)=R_z^++R_{z+b}^-,\\
 v_T&=E_\rho\psi_s(T_0^b-T_{L/2}^b).
 \end{aligned}\tag{DMM63}
\]
后两份斜坡在相同一步的系数相加为一。要证
\[
                         E_\rho\psi_s(D)\le C(v_T+X^{-1}).
 \tag{DMM64}
\]
不直接对两端的跳跃取梯度。

令 \(m_j^T\) 为给 \(A=j\) 的 \(T_0^b\) 的中位数。把两只对面帐篷装进固定正宽且空隙固定的两条带，按 B17 取给号独立的比较，按 B11–12 改回 \(A\)，有
\[
              E_\rho\psi_s(T_z^b-m_A^T)\le 2v_T+C/X
                      \qquad\text{对所有格移 }z .
 \tag{DMM65}
\]
具体可把两带都取长 \(L/4\)，起点在帐篷中心前 \(L/8\)。比较先在 \(z=0\) 作，B17 两个条件边缘都用带起点号，预报取该号的中位数或将两份条件边缘按同圆耦合改回给 \(A\) 的边缘。两端都是同一读法的平移，乘积似然只按概率加权求一次差。用独立另一份在中位数对侧的机会至少一半，再对 \(z\) 用 B11。

给 \(z,z+L/2\) 两切片。可找一只只读切片的号 \(J_z\)，满足 \(\Pr(J_z\ne A)\le C/X\)。在两半内部读反射配对的两只 B11 号，各与 \(A\) 错率 \(O(1/X)\)。给切片后二者独立同律，取其后验众数，失败率不超过两只的错配，再改回 \(A\)。给同两片后 \(R_z^+,R_z^-\) 独立同律。以 \(R_1,R_2,R_3\) 表示三只这种条件样本，\(m_0=m_{J_z}^T\)，有
\[
 2R_1-m_0=(R_1+R_2-m_0)+(R_1+R_3-m_0)-(R_2+R_3-m_0).
 \tag{DMM66}
\]
每个括号都给 DMM65 到 \(C/X\) 的误差。用 \(\psi_s(\sum_{i=1}^l y_i)\le l\sum_i\psi_s(y_i)\)，得 \(E\psi_s(2R_z^\pm-m_A^T)\le C(v_T+X^{-1})\)。在对径处用同一个 \(m_A^T\) 相消，再用 DMM63，证明 DMM64。没有对已给 \(A\) 的两只斜坡断言条件独立。由 DMM61 得 \(v_T\gtrsim1/m\)。

### 8.2　短段间的相关估计

下面写明所需的有界相关，并给出格轴选择。对两只绝对值至多一的实标量 \(F,G\)，若在某一普通轴 \(e\) 上各自仅占长至多 \(2b+4\) 步的一条闭带，中心环距为 \(d_e\) 步，且 \(F,G\) 都在**另一条**轴半移下变号，记 \(v_F=E F^2,v_G=E G^2\)。则
\[
        |E FG|\le C e^{-c d_e/b}\sqrt{v_F v_G}+C X^{-\gamma}.
 \tag{DMM67}
\]
若两只支撑各自是时间上对面的两条带、取差后截幅而变号，在时间中心同在一个长 \(L/8\) 的区间内时也有 DMM67，\(d_e\) 改为两时间中心的距离。后一版本要求两带内单项读法相同，按半移相联，所用是原时间轴。

先证横向。近于 \(12b\) 的情形用 Cauchy。换到 \(e\) 作传递轴，在该轴重做 DMM6–18，原号换成 \(A_e\)。时间半移现在是切向平移。依 [EC4](../physical-echo174/SETUP.md) 的均匀全平移错率，在原号和任一平移号间插入一次均匀平移，可得固定切向平移的错率 \(O(1/X)\)。因而
\[
             \sum_j\Pr(A_e=j)|E[F\mid A_e=j]|\le C/X .
 \tag{DMM68}
\]
把半移前后的积分相减除以二即可。对 \(G\) 同理。这里不将换轴号与原时间号配准。

可平移 DMM3 的整张分段网格，使两只末段都离两带中心至少 \(L/32\)。所排除的四个区间连末段长度总和小于 \(L\)。每只报告嵌入相邻至多五个标准段，必要时端片也留进来。DMM9 前的校验可在这一次平移后重作，仍用同一原 \(A_e\)，常数和删号数一致。每比较一对报告只需各自的误差，无须所有成对位置共用一个删集。

在给号的闭路中，令 \(L_1,L_2\) 为两段空隙的归一连接核，标准段用 \(K_0^\flat\)，末段用 \(K'\)。其中一路至少含一段长 \(\gtrsim m\) 的连续标准段，记为 \(L_2\)。由 DMM13 在迹范数中替换该长段，再用 DMM12 作用于 \(u\)，有
\[
       \|L_2-P_u\|_1\le C X^{-\gamma},\qquad
       \|L_1-P_u\|\le C 4^{-l}+ C X^{-\gamma},
       \qquad l\ge d_e/b-14 .
 \tag{DMM69}
\]
\(l\) 是 \(L_1\) 中标准段数。第二项对至多两只 \(K'\) 作分解，\(Q_u=I-P_u\)，用
\(\|K'-(P_u+Q_u K'Q_u)\|\le C\sqrt\eta\)，其余标准段在 \(Q_u\) 上每段只付 \(1/4\)。若选的较长连接并非按中心距离命名，另一连接的长度也至少是较短环距扣去两端所占和末段所占。

设 \(A_F,A_G\) 是含各自记录的标准段串插入。它们范数至多一，由 DMM17 的条件 Jensen，
\[
 \|A_F^*u\|^2\le\langle u,A_{F^2}u\rangle,\qquad
 \|A_Gu\|^2\le\langle u,A_{G^2}u\rangle .
 \tag{DMM70}
\]
先换 \(L_2\)，再以 DMM69 估
\(\langle u,A_F(L_1-P_u)A_Gu\rangle\)。
取一份报告的边缘时，另一处插入换成标准幂，沿余弧还原 DMM70 右侧为真条件二阶量到 \(O(X^{-\gamma})\)。先在两端用不等式 \(\sqrt{(v+C X^{-\gamma})(w+C X^{-\gamma})}\)，按号 Cauchy 后可将指数 \(\gamma\) 调小。剩下的是给 \(A_e\) 的均值乘积，用 DMM68。遂得横向 DMM67。

时间版本平移网格使所有基准时间带及对面时间带分别处在 DMM18 的两列内。两列交换使截幅差均值为零。在两条平稳链的乘积上，两组间的协方差按 DMM19 的同一条件期望计算，段距至少 \(d_e/b-10\)。按号还原便是时间版本。二者均未把相邻标准段视为独立。

### 8.3　不加整除条件的四维定位

令格胞中心 \(\xi_n=n+\tfrac12{\bf1}\)，\(Y(w)=\sum_n w(\xi_n)y_n\)，\(y_n=\beta\sum_{p\subset n+[0,1]^4}(1-\Re U_p)/(4L^2)\) 如 DZ14。沿固定时间层求和恰为 \(Y_t\)。用步数为单位，\(|\cdot|_{\rm circ}\) 的周期为 \(L\)。置 \(p_*=2m,\ b_\perp=L/p_*\)，
\[
 \begin{aligned}
 \chi_z(\xi)&=(1-|\xi_t-z_t|_{\rm circ}/b)_+
        \prod_{\mu\ne t}(1-|\xi_\mu-z_\mu|_{\rm circ}/b_\perp)_+,\\
 D_z^{\rm box}&=Y(\chi_z-\chi_{z+(L/2)e_t}),\quad
 G_z=[D_z^{\rm box}/s]_{-1}^1,\qquad v_z=E G_z^2 .
 \end{aligned}\tag{DMM71}
\]
此处 \(\chi_z\) 是格胞权，与原式 (58) 的截断乘子无关。先取 \(z_t=0,\ z_\perp=b_\perp i,\ i\in\{0,\ldots,p_*-1\}^3\)，记这组中心为 \(\mathcal Z\)。横向帐篷在每个实点精确成单位分割，中心未必是整数。于是
\[
 \begin{aligned}
 T_0^b-T_{L/2}^b&=\sum_{z\in\mathcal Z}D_z^{\rm box},\\
 v_T&\le \sum_{z\in\mathcal Z}v_z+ E|\sum_{z\in\mathcal Z}G_z|^2
     \le C\sum_{z\in\mathcal Z} v_z+C p_*^6 X^{-\gamma}.
 \end{aligned}\tag{DMM72}
\]
第一项是至少一处截幅的概率上端，其余场按线性和。对两中心选横向环距最大的一轴用 DMM67。格上每个支撑收进切向片时至多增常数层，\(b_\perp<b+1\)。由 \(2\sqrt{v_zv_{z'}}\le v_z+v_{z'}\) 及三维格上指数尾可和，得末式。所有中心只用一次单格积分。由 DMM64、72，
\[
                \max_{z\in\mathcal Z}v_z\ge c_{a_*}/m^4.
 \tag{DMM73}
\]
取一只最大者 \(z_*\)，后续只作**整数格移**，故方差完全相同。若 \(2m\mid L\) 则本来各只就有相同方差。未将非整数平移当作原律对称。

### 8.4　同一批至少 \(c m^4\) 维的有界读数

取固定充分大整数 \(B_0\)，中心选
\[
 \mathcal Z_*=\{z_*+B_0 b\,i:\ i\in\{0,\ldots,\lfloor L/(8B_0 b)\rfloor\}^4\},
 \quad v_*=v_{z_*},\quad W a=\sum_{z\in\mathcal Z_*}a_z G_z/\sqrt{v_*}.
 \tag{DMM74}
\]
\(W a\) 是列的线性组合。时间中心同处一段长 \(L/8\) 内。横向距离最大时用 DMM67 第一版，时间最大时用第二版。每行在除以 \(v_*\) 后，非对角绝对和至多
\[
 C\sum_{i\in\mathbb Z^4\setminus\{0\}}e^{-c B_0 |i|_\infty}
                  +C_{a_*}m^8 X^{-\gamma}<1/4.
 \tag{DMM75}
\]
先取 \(B_0\) 后取层。因此 \(\|W^*W-I\|\le1/4\)，由对称矩阵行和上端即可。每列在时间半移下变号，故 \(E[W a\mid x]=0\)。

单根角亏损 \({\sf A}=\sum_e(1-Q_e)\)。相邻格胞权差至多 \(C/b\)，给面时取周围四格胞均值。减掉根星上的共同系数，按 DY40、[DTX55](../physical-twist183/README.md) 及 [U5](../physical-uniform147/README.md)，若 \(T_e\) 是六面 \(\beta(1-\Re U_p)\) 之和，
\[
 |\Delta_e G_z|\le C T_e/(s b L^2),\quad
 E T_e^2\le C,\qquad
 \langle G_z,{\sf A} G_z\rangle\le C b^2/(s^2 L^4).
 \tag{DMM76}
\]
每只支撑连根星只触及 \(O(b^4)\) 根，不同列没有共触根。故 \({\sf A}\) 的交叉型为零。用 DY7 的 \(1-K\preceq C{\sf A}\) 和 DMM73，对于 \(D_{\rm ang}={\sf A},1-K\) 及每个单位列 \(a\)，
\[
 \langle W a,D_{\rm ang}W a\rangle\le C_{a_*} m^2/(s^2 L^2),\qquad
 \|{\bf1}_{\{0\}}(D_{\rm ang}) W a\|\le C_{a_*} m^4 e^{-cV}.
 \tag{DMM77}
\]
固定根余量来自 DY7 及 \(\|W a\|_\infty\le |\mathcal Z_*|^{1/2}/\sqrt{v_*}\)。因此对固定充分大的 \(C_{a_*}'\) 取
\[
 \boxed{\begin{gathered}
 \Lambda=C_{a_*}'\,m^2/(s^2L^2),\quad
 \inf_{|a|=1}\|{\bf1}_{(0,\Lambda]}(D_{\rm ang})W a\|^2\ge1/2,\\
 \operatorname{rank}{\bf1}_{(0,\Lambda]}(D_{\rm ang})
          \ge |\mathcal Z_*|\gtrsim m^4\asymp(\log X)^{16/3},\\
 \inf_{|a|=1}\langle W a,K^n W a\rangle
                          \ge \tfrac12 e^{-2n\Lambda}\quad(n\ge1).
 \end{gathered}}\tag{DMM78}
\]
正窗外用能量除截点，七批为正自伴收缩，最终 \(\Lambda\le1/2\)。由条件均值为零，末式无总作用固定分量。这里每只 \(G_z\) 原始读数绝对值至多一，归一后上端是 \(1/\sqrt{v_*}\)，并未断言归一后仍统一有界。

按 DTX51–52，若该处原两盒或壳重叠有固定下端，取 \(\alpha=1/3\)。若原两半标量表的重叠有固定下端，取 \(\alpha=1\)。沿 \(Q\to0\)，DMM61 第一项可取 \(s=c_*' M Q^{-\alpha}\)。此时
\[
          \Lambda=C m^2 Q^{2\alpha}/(M^2L^2).
 \tag{DMM79}
\]
相比 DTX75–83，这里轴向段数可到 \((\log X)^{4/3}\)，不需要给那么短的整步作热迹余量假设。代价是窗上端也按所用段数平方增加。DMM58 下的 \(s\) 则可直接取观测所用尺度。这些谱结论没有借助改变原七批或在生产链中加入任何额外桥重抽。


## 9　DAC94 的单位置交换可以另付短段差

这里回到 [DTX26、29、39](../physical-twist183/README.md) 与 DAC93–99 的三实数原表。只给原两张对径切向片 \(W_0\)，按原条件律独立补三半，记各自的作用份额与反射回原位置所读的号为 \((B_i,A_i)\)，\(i=1,2,3\)。\(B_1,B_2\) 可取自同一原场。任意 \(i\ne w\) 均有 \(\Pr(l(B_i+B_w)\ne A_i)=\delta_x\)，这里左边的 \(l(\cdot)\) 是原解码器。取两独立原根，交换第三个数，原律记为 \(P\)，交换律记 \(P_3\)，\({\cal H}_k=\int\min(dP,k\,dP_3)\)。每格 \(k\ge1\) 可取固定常数。只换任意一个位置，结论相同。

### 9.1　暂扣靠切口的短段

令 \(d=\lceil 2\log m\rceil\)，这里只用在删去的段数。取 \(H\ge1\)，写
\[
 \theta_H=E_\rho\psi_H(D),\qquad
 Z_H=d\,\theta_H+m\theta_{mH}.
 \tag{DMM80}
\]
断言沿任意 \(Q\to0\) 子列，取 \(H=c_3\sqrt T\) 如 DMM38，有
\[
 \boxed{\quad
 {\cal H}_k\le p_\circ+C(1+k)\delta_x+
     C\sqrt k\left[e^{-c_4 T}+Z_H^{1/2}+Z_H+
              m4^{-d}+m X^{-\gamma}\right]^{1/2},\qquad
                  p_\circ=\sum_jp_j^2 .
 \quad}\tag{DMM81}
\]
可把 \(m X^{-\gamma}\) 中的 \(\gamma\) 取固定小正常数。与 DAC94 不同，单独查一个位置时在这里要付 DMM80。DTX39 的常数重叠不单独排斥趋零错率。

证法先在一份原场上比较。写 \(\lambda_j\) 为给 \(A_1=j\) 的 \(B_1\) 边缘，\(\Lambda_j\) 为给 \(A_1=j\) 的 \((B_1,B_2)\) 联合律。第二边缘到 \(\lambda_j\) 的按号平均 TV 为 \(O(X^{-1})\)，由 B11 和原半移。用 \(B_1^0,B_2^0\) 各保留标准段编号 \(d,\ldots,m-d-1\)，删去首 \(d\) 段、末 \(d-1\) 只标准段及末段 \(b'\)。两段保留区各长 \(m-2d\) 只标准段。以下 \(G_H^0\) 表半宽 \(H\) 的三角密度，独立于其他变量。
\[
 \begin{gathered}
 {\rm TV}(G_H^0(\cdot-v),G_H^0)\le C\min(1,|v|/H),\qquad
 \int|\widehat G_H^0|\le C/H,\\
 \sum_j p_j\,{\rm TV}\left(
       ({\cal L}_{\Lambda_j}(B_1+B_2))*G_H^0,\
                   \lambda_j*\lambda_j*G_H^0\right)
 \le C\big[Z_H^{1/2}+Z_H+m4^{-d}+m X^{-\gamma}\big].
 \end{gathered}\tag{DMM82}
\]
第一行是平移变差和平方 sinc 积分。以下核对第二行。

在 DMM23 把 \(h,s\) 都取为 \(H\)，中心 \(a_j\) 记为 \(a_j(H)\)。于是 \(r_j^2/H^2+e_j=mE\psi_H(d_*)\)。两处被删的标准段串各自先按单列平稳律，再用 DMM19–23。其和减去段数乘 \(a_j(H)\) 后，在 \(\psi_H\) 下的期望至多
\(C d E_{\mu_j^{\otimes2}}\psi_H(d_*)+C X^{-\gamma}\)。确实删掉至少一项被改的事件付 \(2d\Pr(|d_*|>H)\)，未改时用截断后和的方差除以 \(H^2\)。末段用 DMM49 及 DMM31，故对 \(i=1,2\)，
\[
 \begin{aligned}
 t_j&=(2d-1)a_j(H)+a'_j,\\
 \sum_{j\in{\cal J}} p_j E_{\Lambda_j}
          \psi_H(B_i-B_i^0-t_j)&\le C d(\theta_H+X^{-\gamma}).
 \end{aligned}\tag{DMM83}
\]
完全相同的估计用于两边缘的独立乘积。顺便将相应的整半取 \(\psi_{mH}\) 而中心改为 \(t_j'=(m-1)a_j(mH)+a'_j\)，同样得
\[
  \sum_{j\in{\cal J}}p_j E_{\Lambda_j}\psi_{mH}(B_i-t'_j)
                            \le C m(\theta_{mH}+X^{-\gamma}).
 \tag{DMM84}
\]
这两个中心仅用于证明。未假定 \(B_i\) 在给号后具有有界方差。

两保留区之间各有 \(2d-1\) 只标准段和一只末段。每处连接核为
\((K_0^\flat)^{d-1}K'(K_0^\flat)^d\)，到 \(P_u\) 的**算子范数**至多 \(C(4^{-d}+X^{-\gamma})\)，按 DMM69。两只保留区本身仍各长固定正比例，可以把计入相位后的两只 HS 范数留在它们上，按 DMM13 有界。故给任何实频率 \(w\)，
\[
 \begin{split}
 \big| E_{\Lambda_j} e^{iw(B_1^0+B_2^0)}-
          (E_{\Lambda_j}e^{iwB_1^0})(E_{\Lambda_j}e^{iwB_2^0})\big|
                    \le C(4^{-d}+X^{-\gamma})\qquad(j\in{\cal J}).
 \end{split}\tag{DMM85}
\]
先在 \(\nu_j\) 中把两连接换成 \(P_u\)，归一分母和两个边缘也同样换，才用 DMM16。这里没有长空隙可直接取两条整记录的 TV，故只比较两个插入的乘积。

两侧各加 \(2t_j\) 并卷积 \(G_H^0\)，DMM85 反演给密度差上确界至多 \(C(4^{-d}+X^{-\gamma})/H\)。只在 \(2t_j'\) 周围半径 \(5mH\) 内积分。DMM84 对未删的两个和给区间外的按号平均损失 \(O(m(\theta_{mH}+X^{-\gamma}))\)。用 DMM83 和 DMM82 首行把删段误差换成 TV，按号损失 \(O(\sqrt{d(\theta_H+X^{-\gamma})})\)，同时可用于区间内外。最后把第二边缘换为 \(\lambda_j\)，补入删号，得到 DMM82，必要时减小 \(\gamma\)。

### 9.2　由两份独立给号半圈读出一份的亲和度

给 \(j\)，取两只独立的 \(\lambda_j\) 相加，再加 \(G_H^0\) 噪声，用原 \(l\) 猜 \(j\)，错误概率记 \(q_j\)。DMM38、82 给
\[
            \sum_j p_j q_j\le C[
 e^{-c_4 T}+Z_H^{1/2}+Z_H+m4^{-d}+m X^{-\gamma}].
 \tag{DMM86}
\]
独立实验只是证明中的两次边缘积分，没有把给 \(W_0\) 的三数独立性误写成给号后的独立性。若 \(j\ne r\)，两只边缘的亲和度满足
\[
 {\rm Aff}(\lambda_j,\lambda_r)^2
   ={\rm Aff}(\lambda_j^{\otimes2},\lambda_r^{\otimes2})
             \le\sqrt{q_j}+\sqrt{q_r}.
 \tag{DMM87}
\]
在两份积及共同独立噪声上按是否猜 \(j\) 各用 Cauchy 即可。

把一根三实数投到 \((l(B_1+B_2),B_3)\)。投影与交换第三份对易。投影后到 \((A_3,B_3)\) 的 TV 至多 \(3\delta_x\)，经 \(A_1,l(B_1+B_3)\) 比较。投影可使共同质量增加，换两根表至多付 \(6(1+k)\delta_x\)。在后表中同号的贡献至多 \(p_\circ\)，异号取几何均值，遂有
\[
 {\cal H}_k\le p_\circ+6(1+k)\delta_x+
        \sqrt k\sum_{j\ne r}p_jp_r{\rm Aff}(\lambda_j,\lambda_r)^2
 \le p_\circ+6(1+k)\delta_x+2\sqrt{k\sum_jp_j q_j}.
 \tag{DMM88}
\]
由 DMM86 即证 DMM81。

若单一位置在某个固定 \(k\) 下有 \(\liminf{\cal H}_k>0\)，或 DAC93 的 \(D_{3,i}\) 在固定门槛下有正概率下端，则
\[
 \boxed{\quad Q\ge c\exp[-C(1+(\log m)E D^2)]
         \ge c'\exp[-C'(1+\sigma^2(\log m)/m)] .\quad}
 \tag{DMM89}
\]
其中 \(\sigma^2\) 为 DY24 的首谐波二阶量。确实 \(Z_H\le(d+1/m)E D^2/H^2\)，\(H=c_3\sqrt T\)。若 \(Q\to0\)，DMM81 迫使 \(Z_H\) 留固定下端，其余 \(T=O(1)\) 吸收进常数。又 DY28 对零均值权直接给 \(E D^2\le(2b/L)\sigma^2\le\sigma^2/m\)。只用 DMM80 也有正窗后果。在该单位置下端且 \(Q\to0\) 时
\[
      m E_\rho\psi_{s_*}(D)\gtrsim1,\qquad
          s_*=c_3\sqrt{m T/d},\qquad
          \Lambda=C m d/(T L^2)\quad\text{可用在 DMM78。}
 \tag{DMM90}
\]
因 \(s_*/H=\sqrt{m/d}\in[1,m]\)，\(Z_H\le2m E\psi_{s_*}(D)\)。若无短段上端，仍可用 DAC94–96 的双位置检验。DAC98–99 的两壳同根乘积按原口径保留，本文没有将 DMM82 的独立积分插入那个乘积。


## 10　用接缝两侧的首根展开去掉对数，并允许分数矩

本节给第 9 节另一种估计。只用同一组三实数和同一个实际交换位置。对任意预给 \(0<\nu\le2\)，重新把 DMM3 的 \(\kappa>0\) 取为只依原常数和 \(\nu\) 的充分小常数。仍有 \(m\asymp_\nu\ell^{4/3}\)。所有结论在这同一个 \(m\) 上。令
\[
 {\cal V}_\nu(H)=E_\rho\min\big\{m,(|D|/H)^\nu\big\}
                 \qquad(H>0).
 \tag{DMM91}
\]
在 \(T\) 充分大时，对任意确定的 \(H>0\) 和 \(k\ge1\)，有
\[
 \boxed{\begin{aligned}
 {\cal H}_k
 &\le p_\circ+6(1+k)\delta_x\\
 &\quad+C_\nu\sqrt k\left[e^{-c_4 T}+(H/\sqrt T)^3+
          {\cal V}_\nu(H)^{1/2}+X^{-\gamma}\right]^{1/2}.
 \end{aligned}}\tag{DMM92}
\]
固定 \(k\) 时，若单位置的 \({\cal H}_k\) 有固定正下端，那么
\[
 \boxed{\quad Q\ge c_\nu
      \exp\!\left[-C_\nu\left(1+(E_\rho|D|^\nu)^{2/\nu}\right)\right].
                  \quad}\tag{DMM93}
\]
这里常数也依重叠下端和 \(k\)。例如 \(\nu=1\) 只付一阶绝对矩的平方，\(\nu=2\) 用 DY28 至多付 \(\sigma^2/m\)。DMM92 的截断使少于 \(o(1/m)\) 概率上任意大的作用差可以完全忽略。DMM81 在一些稀少跳动的尺度上仍能更省。接下来证明 DMM92。

### 10.1　只对有界的短段成本取给号比较

记 \(A_0=4^{1/\nu},\ \rho_0=1/(4 A_0)\)，与原号 \(A\)、原律 \(\rho\) 无关。把 DMM11 的 \(1/32\) 改为 \(\rho_0/32\)，依该式后的常数选择即能办到，DMM34 仍成立。于是 DMM12 中标准段在首根外的范数可取 \(q_0\le \rho_0/16\)。以下省去 \(j\in{\cal J}\)，以 \(P=uu^*,\ Q_u=I-P,\ K_0^\flat=K_b/\lambda_b\) 记投影和归一标准核。用 DMM23 的中位数 \(w_j\)，在标准段中**只改读数**，
\[
 \begin{gathered}
 W=\big[(U-w_j)/H\big]_{-m^{1/\nu}}^{m^{1/\nu}},\qquad
 v_j=E_{\mu_j}|W|^\nu,\qquad V_\nu={\cal V}_\nu(H),\\
 \sum_{j\in{\cal J}}p_j v_j\le2V_\nu+C m X^{-\gamma}.
 \end{gathered}\tag{DMM94}
\]
中位数另一侧给二倍，DMM18 只转移上端为 \(m\) 的读数。截断动到一只标准段的平稳概率至多 \(v_j/m\)。DMM18 后的单列比较在每半圈只付一次，全部标准段合计至多 \(2v_j+C X^{-\gamma}\)。末段 \(U'\) 换成 \(a'_j\)，由 DMM49–50 第一项和 DMM31 直接得
\[
 \sum_{j\in{\cal J}}p_j E_{\mu'_j}\psi_H(U'-a'_j)
       \le C(E_\rho\psi_H(D)+X^{-\gamma})
       \le C(V_\nu+X^{-\gamma}).
 \tag{DMM95}
\]
这是因为 \(\psi_H(y)\le\min\{m,(|y|/H)^\nu\}\)。以上允许 \(H\) 小于一。只在本节把两个半圈的和减去 \(2[(m-1)w_j+a'_j]\) 再除以 \(H\)。

现取偶概率密度 \(g(y)=c\,\operatorname{sinc}^4(y/4)\)，\(g_2=g*g\)。由四份均匀卷积及显式求导，
\[
 \operatorname{supp}\widehat g\subset[-1,1],\quad
 |g(y)|+|g'(y)|+g_2(y)\le C(1+|y|)^{-4},\quad
 {\rm TV}(g_2(\cdot-z),g_2)\le C\min(1,|z|).
 \tag{DMM96}
\]
卷积尾在至少一个自变量绝对值达到 \(|y|/2\) 的两部分上分别估。于是两边各加 \(g_2\) 后，截断和末段替换在给号平均 TV 中至多损失 \(C(V_\nu+\sqrt{V_\nu}+X^{-\gamma})\)，按 DMM94–95 和 Cauchy。两边指 DMM82 的真正两半和与独立给号两半和。余下独立一边的两只标准串由 DMM18 后的单列比较各自可取平稳链，余下真实一边由 DMM16 可取闭路。以下可设 \(V_\nu\le1\)，否则 DMM92 已足。给定任意小的固定 \(v_0>0\)，删去 \(v_j>v_0\) 的号总失 \(O_{v_0}(V_\nu+m X^{-\gamma})\)。

### 10.2　带相位的次空间仍有小范数

用片 Haar 空间上的带核 \(C=C(t)=\lambda_b^{-1}K_b[e^{itW}]\)，与 DMM24 的平稳表示酉等价。记 \(D_c=Q_u C Q_u\) 作用在 \(Q_u\) 中。对 \(|t|\le1,\ v_j\le v_0\)，
\[
 \|C\|\le1,\quad \|D_c\|\le\rho_0,\quad
      \|Q_u C u\|^2,\ \|u^* C Q_u\|^2\le4v_j .
 \tag{DMM97}
\]
最后两项用 \(|1-e^{itW}|^2\le4|W|^\nu\) 和条件 Jensen。中项不能只据加权核的均方误差。转到 DMM17，在平稳片律上给两单位函数 \(f,h\)，令 \(b_\nu=\min(1,\nu),\ a_\nu=b_\nu/\nu\)。分 \(|f|,|h|\le B\) 和余集。前者对 \(|\langle f,(C-K_0^\flat)h\rangle|\) 至多付 \(2B^2 v_j^{a_\nu}\)。在 \(|f|>B\) 上，付
\[
 2E[|f(X_0)|{\bf1}_{|f(X_0)|>B}|h(Y)|]\le 2/B+2q_0.
 \tag{DMM98}
\]
这由乘积均值和中心化的二范间隔给出。另一侧同样。于是 \(\|D_c\|\le5q_0+4/B+2B^2 v_j^{a_\nu}\)。先固定够大的 \(B\)，再取够小的 \(v_0\) 即证。常数在 \(\nu\downarrow0\) 时不声称一致。

令 \(n=m-1,\ S=K'/\langle u,K'u\rangle,\ S_q=Q_u S Q_u\)。此处 \(S\) 只表示末段核。它不带相位，\(\|S\|\le2,\ \|(S-I)u\|\le C\sqrt\eta\)，故
\[
 \|S-(P+S_q)\|\le C\sqrt\eta,\qquad
 \|C^n\|_{\rm HS}\le C,\qquad
 \|D_c^n\|_{\rm HS}\le C(n+1)\rho_0^{\lfloor n/2\rfloor}.
 \tag{DMM99}
\]
中项逐点支配后用 DMM13。末项先在 \(l=\lceil n/2\rceil\) 上用 \(C^l\) 的同一 HS 界，再在整空间把 \(D_c\) 补零。单次 \(C-D_c\) 的秩至多二、范数至多二。望远镜展开换这 \(l\) 处的 HS 代价为 \(O(l)\)。剩余 \(\lfloor n/2\rfloor\) 步用 DMM97。

### 10.3　每次穿过切口只用两侧直到首次首根的段数

置 \(a_l=u^* C^l u,\ a_0=1\)，这是长度 \(l\) 的平稳串总读数的特征函数。对 \(i,j'\ge1\) 定义列、行和标量
\[
 L_i=D_c^{i-1} Q_u C u,\qquad
 R_{j'}=u^*C Q_u D_c^{j'-1},\qquad
 h_{j'i}=R_{j'} S_q L_i .
 \tag{DMM100}
\]
\(j'\) 是步数，未改变省略的原号 \(j\)。核心估计是存在只依 \(\nu\) 和前件的 \(C_\nu\) 使
\[
 \boxed{\quad
  \sum_{i,j'\ge1,\ i,j'\le n}
       \|\mathcal F^{-1}(\widehat g\,h_{j'i})\|_1
       \le C_\nu(\widehat v_j+\widehat v_j^{a_\nu}),\qquad
       \widehat v_j=v_j+C m\sqrt\eta .
 \quad}\tag{DMM101}
\]
逆变换取与特征函数相配的符号，\(g\) 是偶函数。只把接缝附近的这串标量倒变换。若先把大约 \(m\) 步一并反演到密度上确界，再乘大区间长度，就要付第 9 节的对数。

令 \(l=i+j'\)。在 \(|t|\le1\)，DMM97 给
\[
 |h_{j'i}(t)|\le8v_j\rho_0^{l-2},\qquad
 \int_{|y|\le A_0^l}|\mathcal F^{-1}(\widehat g h_{j'i})(y)|\,dy
              \le C_\nu v_j\,4^{-l}.
 \tag{DMM102}
\]
外部须控制总变差。把 \(h_{j'i}\) 中每两核间的 \(Q_u\) 展成 \(I-P\)。两侧分别有 \(j'\) 处、\(i\) 处，合计 \(l\) 处。故 \(h_{j'i}\) 为一只实有符号测度 \(\sigma_{j'i}\) 的特征函数，该测度为至多 \(2^l\) 个正概率测度带符号之和，满足
\[
 \sigma_{j'i}(\mathbb R)=0,\qquad
       \int |z|^\nu\,d|\sigma_{j'i}|(z)
                       \le 2^l l^2\widehat v_j .
 \tag{DMM103}
\]
确实取 \(t=0\) 各 \(K_0^\flat,P\) 都固定 \(u\)，只有一次 \(S\)，\(\langle u,Su\rangle=1\)，故每个正项质量一。总质量零因 \(Q_u C(0)u=0\)。对每个正项只标一段的 \(|W|^\nu\)，其它标准段全恢复 \(K_0^\flat\)。唯一的 \(S\) 在被标段一侧，其作用于 \(u\) 的误差 \(O(\sqrt\eta)\) 只乘标段的算子范数上端 \(m\)，中间算子均为收缩。所以单段矩至多 \(\widehat v_j\)。各正项内部用
\(|\sum z_i|^\nu\le l^{(\nu-1)_+}\sum|z_i|^\nu\)。这一步无需把无界矩从原条件律转给平稳边缘。

令 \(R=A_0^l\)。用总质量零，在卷积内把 \(g(y-z)\) 换成 \(g(y-z)-g(y)\)。当 \(|z|>R/2\)，在 \(|y|>R\) 上的一范上端取二。否则用 DMM96 的导数尾及一范之小，至多 \(C\min(1,|z|R^{-3})\le C |z|^{b_\nu} R^{-3 b_\nu}\)。对每个正概率测度用 Jensen，因 \(3b_\nu\ge\nu\) 得
\[
 \int_{|y|> A_0^l}|\mathcal F^{-1}(\widehat g h_{j'i})(y)|\,dy
 \le C_\nu\,2^l l^2 A_0^{-\nu l}
                (\widehat v_j+\widehat v_j^{a_\nu})
 = C_\nu l^2 2^{-l}(\widehat v_j+\widehat v_j^{a_\nu}).
 \tag{DMM104}
\]
每个 \(l\) 至多有 \(l-1\) 对，合并 DMM102 即为 DMM101。这正是能选任意固定分数矩的地方，\(A_0\) 和 DMM97 的范数上端需一同预定。

### 10.4　合上两处切口

在 \(C^n\) 内部插入 \(P+Q_u\)，按从两端首次见 \(P\) 的位置归并。精确地，
\[
 \begin{aligned}
 Q_u C^n u&=\sum_{i=1}^n L_i a_{n-i},\qquad
 u^* C^n Q_u=\sum_{j'=1}^n a_{n-j'}R_{j'},\\
 Q_u C^n Q_u&=D_c^n+E_n,\qquad
 E_n=\sum_{\substack{i,j'\ge1\\i+j'\le n}}
                 L_i a_{n-i-j'}R_{j'} .
 \end{aligned}\tag{DMM105}
\]
首尾两次见的 \(P\) 为同一处时，恰取 \(a_0=1\)。不曾见 \(P\) 的一项保留为 \(D_c^n\)。故
\(\|E_n\|_{\rm HS}\le C\) 在所用频带上成立，由 DMM99、105。

闭路的特征函数为 \(\operatorname{Tr}[(C^n S)^2]\) 除以在零频的值。零频分母 \(1+O(X^{-\gamma})\) 由 DMM12–13，亦可在两处 \(C(0)^n\) 直接取 \(P\)。在 \(|t|\le1\)，用 DMM99 替换两次 \(S\) 和两次 \(Q_u C^n Q_u\) 中的不见首根项。分别以两长段的 HS 界付迹，得
\[
 \begin{aligned}
 \frac{\operatorname{Tr}[(C^n S)^2]}{\operatorname{Tr}[(C(0)^n S)^2]}-a_n^2
 &=2(u^* C^n Q_u) S_q (Q_u C^n u)
        +\operatorname{Tr}(E_n S_q E_n S_q)+O(X^{-\gamma}) .
 \end{aligned}\tag{DMM106}
\]
两个 \(S\) 都取首根即为 \(a_n^2\)，只取一个给二倍交叉项。\(m\gg\log X\)，故 DMM99 的余项足够。这里未对 \(C(t)\) 的谱作自伴假设。

按 DMM105，交叉项是 \(a_{n-j'}h_{j'i}a_{n-i}\) 的和，第二项是
\(a_{n-i-j'}a_{n-i'-j''}h_{j'i'}h_{j''i}\)
的和，分别在 DMM105 的下标范围内。乘 \(\widehat g^2\) 后反演，一只 \(a_l\) 只卷积概率测度。交叉项给一只 \(h\) 配一份 \(g\)，第二项给两只 \(h\) 各配一份。用卷积一范不等式，两项代价至多是 DMM101 左端的二倍及其平方。频带上的 \(O(X^{-\gamma})\) 余项反演只给密度上确界。先在 \(|y|\le X^{\gamma/2}\) 内用，外面直接对左侧两份概率密度用尾界。截断标量和绝对值至多 \(2m^{1+1/\nu}=o(X^{\gamma/2})\)，外部质量由 DMM96 付。故以 \(G_H(dz)=g_2(z/H)\,dz/H\) 表示回到原单位的平滑律，有
\[
 \boxed{\begin{split}
 &\sum_j p_j\,{\rm TV}\left(
       ({\cal L}_{\Lambda_j}(B_1+B_2))*G_H,\
                   \lambda_j*\lambda_j*G_H\right)\\
 &\hspace{20mm}\le C_\nu({\cal V}_\nu(H)^{1/2}+X^{-\gamma}).
 \end{split}}\tag{DMM107}
\]
最后用 \(a_\nu\ge1/2\)，在所留 \(v_j\le v_0\) 的号上 DMM101 及其平方至多 \(C_\nu\sqrt{\widehat v_j}\)。按 DMM94 和 Cauchy 求和，补删号并加回 DMM95 的费用，减小 \(\gamma\) 即可。\(V_\nu>1\) 时直接用 TV 至多一。DMM107 不要求 \(Q\) 小，它是只在真实第一半号上作的给号平滑比较。未声称两份未加噪声的整半记录变得独立。

### 10.5　同一原表的读法

由 DMM96，\(G_H\) 落在 \([-c_3\sqrt T,c_3\sqrt T]\) 外的概率至多 \(C(H/\sqrt T)^3\)。用 DMM107 替换 DMM82，原样应用 DMM38、86–88 即得 DMM92。记 \(w={\cal V}_\nu(\sqrt T)\)。在 \(0<w\le1\) 时取 \(H=\sqrt T w^{1/(6+\nu)}\)，有 \(V_\nu\le w^{6/(6+\nu)}\)。\(w=0\) 时令 \(H\downarrow0\)，\(w>1\) 时直接放大常数。得到只用一只原段的
\[
 {\cal H}_k\le p_\circ+6(1+k)\delta_x+
 C_\nu\sqrt k\left[e^{-c_4 T}+X^{-\gamma}+
              {\cal V}_\nu(\sqrt T)^{3/(6+\nu)}\right]^{1/2}.
 \tag{DMM108}
\]
固定单位置下端沿 \(Q\to0\) 迫使 \(w\gtrsim1\)，而 \(w\le E|D|^\nu/T^{\nu/2}\)。这给 DMM93，\(T\) 有界时吸收到前置常数。还可将所需的一只原段下端化成
\[
 mE_\rho\psi_{\sqrt{mT}}(D)\gtrsim1,\qquad
       \Lambda=C_\nu m/(T L^2)\quad\text{可用在 DMM78。}
 \tag{DMM109}
\]
确实设 \(z=m E\psi_{\sqrt{mT}}(D)\)，则 \(w\le z^{\nu/2}+z\)，在 \(|D|\le\sqrt T\) 用 Jensen，外部用二次幂截到 \(m\)。因此 DMM90 中的 \(d\) 在此处可以去掉。若已测得 \(\sigma^2=O(m)\)，DMM93 的 \(\nu=2\) 直接给固定下端。也允许 \(\sigma^2\) 被稀有大值任意放大而 \(w\) 小。

另一个定量写法不取先验重叠门槛。给原 DAC93 的某一位置边缘，\(a\ge1\)，有
\[
 \Pr_\rho(D_{3,i}\le a)\le {\cal H}_a
 \le p_\circ+6(1+a)\delta_x+
   C_\nu\sqrt a\left[e^{-c_4 T}+X^{-\gamma}+
     \left(E\min\{m,(|D|/\sqrt T)^\nu\}\right)^{3/(6+\nu)}\right]^{1/2}.
 \tag{DMM110}
\]
左端是原两根三数抽样的概率，在密度比分母零处用 DAC93 约定。这里没有要求另一位置也受控。各阈值可以按格取，增长的 \(a\) 必须保留在费用里。没有实证原场单位置重叠的无条件下端。

### 10.6　整份路径先作截断，半圈差还给反向比较

可以把第 10 节的检验改为完全有界的一只积分，并给出一个不使用短段观测的判据。置
\[
 \begin{gathered}
 {\cal B}_\nu(H)=E_\rho\min\left(1,\frac1m
                   \sum_{i<N}(|D_i|/H)^\nu\right)\le \min(1,{\cal V}_\nu(H)),\\
 b(s)=E_\rho\min\left(1,\sum_{i<N}\psi_s(D_i)\right)
       ={\cal B}_2(s/\sqrt m),\qquad s>0 .
 \end{gathered}\tag{DMM111}
\]
DMM92、107、108、110 的右端均可把 \({\cal V}_\nu\) 换为 \({\cal B}_\nu\)。确实，先在各个和项也截到一，外面有同一截断所以数值不变。DMM18–21 应用于
\(F(y)=\min(1,(|y|/H)^\nu/m)\)，中位数给
\[
 \sum_{j\in{\cal J}}p_j\min(1,v_j)\le32{\cal B}_\nu(H)+C X^{-\gamma},
 \qquad E_\rho\psi_H(D)\le3{\cal B}_\nu(H).
 \tag{DMM112}
\]
第二式逐样本用 \(m^{-1}\sum_{i<N}\psi_H(D_i)\) 不超过 DMM111 截后量，再用平移。故 DMM94–95 的费用在先删 \(v_j>v_0\) 后由 DMM112 以同一方式支付，证明 DMM107 的替换。DMM108 的优化也不变，因为 \(H\) 减少到原来的 \(\lambda\) 倍，\(0<\lambda\le1\)，新积分至多增到原来的 \(\lambda^{-\nu}\) 倍。特别在单位置有固定正下端而 \(Q\to0\) 时，\({\cal B}_\nu(\sqrt T)\gtrsim1\)。即便有若干号上的大值把 \(E|D|^\nu\) 推至任意大，若这些号的总质量趋零也无法单独支付这个下端。

下面的比较只要 DMM1 和第 2 节的 \(\kappa\)。对 \(Y=x\) 或 \(\Delta\)，允许任意确定的实数表 \(c_j\) 随格改变。对所有 \(s>0\) 有
\[
 \boxed{\begin{gathered}
 c\,b(s)-C X^{-\gamma}\le
        \inf_{(c_j)} E_\rho\psi_s(Y-c_A)
           \le C b(s)+C X^{-\gamma},\\
 c\,b(s)-C X^{-\gamma}\le E_\rho\psi_s(\Delta)
           \le C b(s)+C X^{-\gamma}.
 \end{gathered}}\tag{DMM113}
\]
这里的 \(c_A\) 只是给号的一张查表。上端仍用 DMM51 的四项，但直接取截后期望。对标准串，DMM23 取 \(h=s\)，即截到一所用的幅度为 \(s\)。DMM23 的中位数证明对任意 \(s=h>0\) 都成立。截断发生的概率和未改时用截后方差除以 \(s^2\)，各至多 \(C m E_{\mu_j^{\otimes2}}\psi_s(d_*)\)，也都可以取与一之小。用 DMM18–21 对 \(F=\psi_s\) 求和，合计至多 \(C b(s)+C X^{-\gamma}\)。末段用 DMM50 第一式及 DMM31，注意 \(E_\rho\psi_s(D)\le b(s)\)。总和用 DMM51 的中心，半圈差直接取零。四项合并用 DMM66 后的截断和不等式。

下端需要把 DMM29 中的前因子改为 \(1+O(X^{-\gamma})\)。DMM11 对 \(K'\) 同样给余维一的二次型上端，以 DMM12 的 \(u\) 为试向量，\(\|(K'-I)u\|\le C\sqrt\eta\) 且次根至多 \(1/32\)，故 \(\|K'\|=1+O(\sqrt\eta)\)。DMM29 里两处长串各自的 HS 上端由 DMM13 为 \(1+O(X^{-\gamma})\)，所有标准段留下的首根因子 \(\lambda_b^{2m-2}=1+O(X^{-\gamma})\)。分母由 DMM14 也是此量级。因而对任意 \(u_0\in[0,1]\) 及 \(j\in{\cal J}\)，取 \(t=u_0/s\)，有
\[
 \begin{gathered}
 1-\Re E_\rho[e^{it(Y-c_j)}\mid A=j]
       \ge 1-\exp[-c_* z(u_0)]-C X^{-\gamma},\\
 z(u_0)=m\Psi_j(2u_0/s),\qquad
 z_* =m E_{\mu_j^{\otimes2}}\psi_s(d_*),\\
 0\le z(u_0)\le 2z_*,\qquad
                \int_0^1 z(u_0)\,du_0\ge c z_* .
 \end{gathered}\tag{DMM114}
\]
末行用 \(1-\cos(2v)\le2\min(1,v^2)\) 和 DMM36。若 \(z_*>0\)，对 \(1-e^{-c_* z}\) 在 \([0,2z_*]\) 取弦下端，所以积分至少 \(c'\min(1,z_*)\)。若 \(z_*=0\) 同样成立。首行左边的积分至多 \(C E_\rho[\psi_s(Y-c_j)\mid A=j]\)。DMM18 和 DMM19 的上端给
\(b(s)\le\sum_{j\in{\cal J}}p_j\min(1,z_*)+C X^{-\gamma}\)。
按号求和完成 DMM113。反向比较用的是每只号的模上端，任意的表均可在取模前减去。

于是固定 \(k\)、单一位置 \(\liminf{\cal H}_k>0\) 时，沿任何 \(Q\to0\) 子列，在第 10 节的同一 \(m\) 上有
\[
 \boxed{\quad
 \Pr_\rho(|\Delta|>c\sqrt{m T})\ge c,\qquad
 \inf_{(c_j)}\Pr_\rho(|x-c_A|>c\sqrt{m T})\ge c .
 \quad}\tag{DMM115}
\]
确实在 DMM111 中取 \(H=\sqrt T\)，按样本用 \(N/m\le1\) 与幂均值，得
\({\cal B}_\nu(\sqrt T)\le b(\sqrt{mT})^{\nu/2}\)，最后用凹性取期望。用 DMM112 前的替换即得 \(b(\sqrt{mT})\gtrsim1\)。再用 DMM113 和 \(\psi_s(y)\le a^2+{\bf1}_{|y|>as}\) 取小的固定 \(a>0\)。特别可以固定 \(\nu=2\)。在此固定单位置前件下，有只依前件的 \(\epsilon_*>0\)，若某个确定 \(R\ge0\) 满足以下任一式，
\[
 \boxed{\begin{gathered}
 \Pr_\rho(|\Delta|>R)\le\epsilon_*
   \qquad\text{或}\qquad
     \inf_{(c_j)}\Pr_\rho(|x-c_A|>R)\le\epsilon_* ,\\
 \text{则}\qquad Q\ge c\exp[-C(1+R^2/m)] .
 \end{gathered}}\tag{DMM116}
\]
只需在大 \(T\) 时用 DMM115，取 \(\epsilon_*<c\)，于是 \(R>c\sqrt{mT}\)。大 \(T\) 的阈值可由 DMM108、112–114 一致取得。若 \(R=O((\log X)^{2/3})\)，为固定下端。这条只用原半圈差的一只分位数及一次交换的重叠，未假设真实半圈有方差上端。

若侧重 DAC93 的单一交比，可在 \(\nu=2\) 时直接把 DMM110 写成
\[
 \Pr(D_{3,i}\le a)\le p_\circ+6(1+a)\delta_x+
 C\sqrt a\left[e^{-cT}+X^{-\gamma}
             +\left(E_\rho\min(1,\Delta^2/(mT))\right)^{3/16}\right]
 \qquad(a\ge1).
\]
这是 DMM111 的等式及 DMM113 的下端，重新选择小正常数 \(c,\gamma\)。末项还可换成 \((\inf_{(c_j)}E_\rho\psi_{\sqrt{mT}}(x-c_A))^{3/16}\)。这里要求 \(T\) 充分大，所查 \(\Delta\) 来自一份原场。没有对交换后两根的真号另作条件独立假设。

## 11　反向核查

### 11.1　两步收缩中的频率

取两点均匀片律，下一片独立均匀，读 \(U={\bf1}_{X_0\ne Y}\)。在 \(t=\pi\) 时 \(e^{itU}=(-1)^{X_0}(-1)^Y\)。故
\[
 \|C(\pi)^2\|=1,\qquad \Psi(\pi)=1,\quad\Psi(2\pi)=0.
 \tag{DMM117}
\]
这是 DMM24 的可逆正转移，普通转移在常数正交补上为零。若把 DMM28 的两倍频率去掉即为假。

### 11.2　单次交换的常数可与真实正步、整圈谱尾和均匀裸倾斜共存

以下构造一轴正传递对照。它不服从原 Wilson 面权，不能当作同史反例。目的在核查 DMM81 需要额外标量控制的原因。与 DTX39 的抽象条件三数不同，下面在每格都用同一齐次真实一步和同一可加作用，给端片的三份均为这只传递的真桥。

令 \(M=2^d\to\infty\)，取有限域 \(F=\mathbb F_{2^d}\)，\(G=F^2\) 视作 \(2d\) 位二元向量，各位异或记为 \(\oplus\)。非零向量若属于 \(V_j=\{(z,jz):z\in F\}\)，就唯一确定 \(j\)。标签用域元素的固定整数编号 \(0,\ldots,M-1\)。取
\[
 \begin{gathered}
 L=8\cdot 2^{d^3+8d},\quad \beta=\log L,\quad V=L^4,\quad
 Q_*=M^9,\quad H_*=M^4,\quad \epsilon=M^{-10},\\
 J=(1-\epsilon/L)I+(\epsilon/L)\Pi_F,\qquad
 P=(1-M/L)I+(M/L)\Pi_G,\qquad
 C_\beta=J\otimes P .
 \end{gathered}\tag{DMM118}
\]
\(\Pi\) 各为均匀平均。一片是 \((j,y)\in F\times G\)。每物理格步用两小步，先 \(C_\beta\) 再 \(C_\beta^*\)，在场上保留中间状态。\(C_\beta\) 的小步由 \((j,y)\) 到 \((k,z)\)。在给定它后取三只独立标记，各小步也独立。

* 以概率 \(M/L\) 在 \(V_j\) 中取均匀向量 \(\xi\)，否则取零。
* 以概率 \((\log 3)/L\) 置 \(a=1\) 且在 \(G\) 中取均匀 \(\eta\)，否则 \(a=0,\eta=0\)。
* 以概率 \(M/L\) 取向量 \(R\)，各位独立均匀于 \(0,\ldots,H_*-1\)，否则取零。

第二小步的原端和末端按转置读。定义非负小步读数，方括号内仅第一项先作异或，随后各项用普通整数加法，
\[
 U=M\left\{\sum_{i=0}^{2d-1} Q_*^i
        [(y\oplus z)_i+\xi_i+\eta_i+2R_i]
        +Q_*^{2d} a+Q_*^{2d+1} a\,{\rm index}(j)\right\}.
 \tag{DMM119}
\]
另配 \(V\) 只独立单位四元数，每物理格步 \(L^3\) 只，概率 Haar 加权 \(e^{-\beta(1-\Re g)}\)。总作用数与均匀裸倾斜用
\[
 \begin{gathered}
 x_*=\sum U+L^{-2}\sum_g\beta(1-\Re g),\qquad S_*=L^2 x_*/\beta,\\
 C_s(i,l)=C_\beta(i,l)\ E[\exp(-(s-\beta)L^2 U/\beta)\mid i,l],\\
 T_*(s)=C_s C_s^*\, [c(s)/c(\beta)]^{L^3},\qquad
 c(s)=\int e^{-s(1-\Re g)}dg .
 \end{gathered}\tag{DMM120}
\]
星号只用于本例。相当于冻结一个参考权再乘同一 \(e^{-sS_*}\)，在每个实 \(s\) 上一步逐元严格正且算子半正定。\(C_s^*\) 在这里指实转置，若要复延拓则一直取转置。半圈恰有 \(L\) 个小步，闭路全在原处取迹。标定点的首根单重，首根归零后
\[
 K_*(t)=
 [1+(M-1)(1-\epsilon/L)^{2tL}]
 [1+(M^2-1)(1-M/L)^{2tL}]=M+O(M\epsilon)+o(M^{-p})
 \tag{DMM121}
\]
对所有固定 \(p>0,\ K_0\ell^{-1/3}\le t\le2\) 的实际步，\(\ell=\log M\)。所以一轴 B1、普通 S1 的三个迹和 \(X_*=M+o(1)\) 都成立。\(J\) 的更新用独立重选均匀状态实现，闭路中无重选的质量至少 \((1-\epsilon/L)^{2L}\)，因分母 \(\operatorname{Tr}J^{2L}\le M\)。取两片相同则报告该号，否则取两者中较小，先验和错率符合 B11。此例不声称实现原四向谱的几何关系。

第一，原总数可以读号。单只 Haar 读数 \(\beta(1-\Re g)\) 的密度正比于 \(e^{-w}\sqrt{w(2\beta-w)}\) 在 \(0<w<2\beta\) 上的限制。除去共同因子 \(\sqrt{2\beta}\)，以 \(e^{-w}\sqrt w\) 作支配，前三个原点矩收敛到形状 \(3/2\)、率一的伽马律的相应矩。故 Haar 总项方差趋于 \(3/2\)。扣均值后按最近 \(M\) 倍取整，错误 \(O(M^{-2})\)。各类稀少标记以及 \(P\) 的重选次数在全圈均不超过 \(M^2\)，例外 \(o(1)\)。前三者用一阶矩，\(P\) 的重选计数在至少一次重选后闭合的权与无条件相同，零次闭合的额外权至多 \(M^2e^{-2M}\)。因而各位总数小于 \(Q_*\)，没有进位。常标签下，若有一次 \(a=1\)，最高两位相除得号。否则将低 \(2d\) 位各模二，全部端点异或沿闭路消去。有至少一次 \(\xi\) 被激活时所得为 \(V_j\) 的均匀向量，零的概率 \(1/M\)。无激活概率至多 \(e^{-2M}\)。所以 \(Q_*\) 作为进位基数固定如 DMM118，而原号的后验亏损满足
\[
            Q_{\rm model}\le C/M+o(1)\ \longrightarrow\ 0.
 \tag{DMM122}
\]

第二，三份真半圈按 DAC93 抽。允许把 \(P\) 重选时的目标保留为隐藏变量。每一半至少一次 \(P\) 重选、一次 \(\xi\) 激活、一次 \(R\) 激活，且四类次数各不超 \(M^2\)，合计失败 \(o(1)\)。每一半的边缘来自一份原圆，故可在三份上取并。两端 \(y,z\) 到均匀独立的 TV 为 \(o(1)\)，由 \(P^L=\Pi_G+(1-M/L)^L(I-\Pi_G)\) 在闭路上逐点相乘即得。可把 \(j\) 的各半换为全程常标签，所失仍为 \(o(1)\)。标记激活的指示相互独立并且与状态路径独立。

固定每半的激活指标，模二前的低位计数向量为 \(C+2\sum R\)，\(C\) 每位至多 \(3M^2\)。仅移动第一次激活的 \(R\)，将计数改为 \((C\bmod2)+2\sum R\)，TV 至多
\[
                   2d\, 3M^2/H_*=o(1) .
 \tag{DMM123}
\]
给其余量后的均匀整数平移逐位相加即可。普通整数读数、最高两位和独立 Haar 噪声再作推前不会增大 TV。因而两根的六只真报告在 \(o(1)\) TV 内可按以下读法生成。每半的低位只保留本半独立的偶数填充及
\[
     y\oplus z\oplus \xi_{\rm sum}\oplus\eta_{\rm sum} .
 \tag{DMM124}
\]
同根 \(y\oplus z\) 共享且为 \(G\) 上均匀。每半 \(\xi_{\rm sum}\) 在 \(V_j\) 上均匀，出现过 \(a=1\) 的半圈再加独立的 \(G\) 均匀量。式中 sum 均为异或和。若用有条件的真桥，给路径后端点的异或仍按路径消去，故未把三条桥的端点分开抽。

两根都限前两半出现 \(a=1\)、第三半未出现。条件于此，前两半的低位各自独立均匀加各自填充，最高两位仍显示号。第三半积去共享且未被前两半使用的均匀量后，其低位也独立于号和前两半，最高两位为零。第三半的交换保持这份次律。出现概率 \(1-(1-\log(3)/L)^L\to 2/3\)，故
\[
 \liminf {\cal H}_1\ge[(2/3)^2(1/3)]^2=16/729 .
 \tag{DMM125}
\]
DTX29 由 DMM122 给相反上端。DAC94 的两个不同位置仍不能同时有固定门槛的正质量。这个例子说明即使有正传递、固定宽裕的独立角噪声、短时谱尾和同一裸倾斜，也须另证单交换所需的物理约束。例中巨大的编码权和额外隐状态没有四维 Wilson 的局部单面结构或七批动力学。

## 12　换轴、热宽及裸格边界

沿 [DZ73–74](../physical-thermal181/README.md) 和 [DAC62 所在节](../physical-action184/README.md) 核对限序。以下对照不提供 DMM1 的反例。

* 紧致 \(U(1)\) 全部同向边加同一角 \(\vartheta\)，作用、各只 \(D_i\)、\(B_h(s)\) 和 DMM30 全不变。该向绕圈多 \(e^{iL\vartheta}\)。不能用作用恢复平坦角。去纵向与谐和的自由 Maxwell 有 \(3n_c(V-1)\) 个欧氏实平方数，\(n_c=1,3\)，故 \(\operatorname{Var}x=3n_c(V-1)/(2V)\)。自由紫外比热有界也允许无质量。保留紧圆整数电磁通量时三色 \(\varrho^{-3}\) 的三迹比 \(64/27\)，没有代入 S1。
* 记纵长 \(x_b\)、横宽 \(Y_b,Z_b\)。一色和三色 Maxwell 的首模满足
\[
 a_{\rm lat} E=2\operatorname{arsinh}\sin(\pi a_{\rm lat}/x_b),\qquad
 x_b E\to2\pi,\qquad
          \lambda_{\rm aux}^{(2)}=8\sin^2(\pi a_{\rm lat}/x_b).
 \tag{DMM126}
\]
  每只定形物理盒先加细。方盒 \(x_b=Y_b\to\infty\)，固定 \(Z_b\) 时 \(Y_b E\to2\pi\)。固定 \(Y_b,Z_b\) 再令 \(x_b\to\infty\) 时 \(Y_b E\to0\)。只增长传递时间而空间 \(x_b\) 固定时，能量仍为 \(2\pi/x_b\)。三色只改重数。
* 固定形状共形表 \(1+3e^{-t/2}\) 的三迹行列式为 \(3e^{-1/2}(1-e^{-1/2})^2>0\)，同比热秩可有界，物理能量仍按盒长倒数消失。Banks–Zaks 形式两圈 \(2-40z\) 在 \(1/20\) 消失不判定相。 \(\mathcal N=4\) 超对称的热反周期自旋结构随换轴搬运，超迹不能给 DMM17 的正概率。积去物质也未保留原 Wilson 条件桥。三维 Ising 解禁闭比较固定临界热宽 \(Z_c=1/T_c\)，只增其余三向，\(Z_c/u_j\to0\)。先固定裸 \(N_\tau\) 加细则 \(N_\tau a_{\rm lat}\to0\)。两者都未沿原四向同比限序。
* \(\beta\asymp\log L\) 时 \(4\sin^2(\pi/L)\ll1/\beta\)。裸 \(1/\beta\) 乘 \(a_{\rm lat}^{-2}\) 不能给出物理质量。归一正弦余弦对的逐点平方和 \(2/V\) 对首模和 \(k=\pi/2\) 紫外模相同，后者辅助二次根为四。DMM78 给辅助角向正窗的**上端**，单根角亏损与原物理传递的谱不混同。原式 (58) 中 \(d\chi\)、有序色括号和混合项未删或逐项定号。DMM65–66、81–88 中的附加样本只为积分，未修改原式 (29)。


## 13　独立复算范围

在项目根目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-moment185/check.py --lean
~~~

[确定性复算](check.py) 与 [Lean 有限步骤](Audit.lean) 同目录。四元数面权、时间层反射的基础函数及本机已有 Lean 缓存的只读加载口沿用 [第 184 轮复算](../physical-action184/check.py)。本轮另作以下核查。

* 在 \(8^4\) 一只确定的 \(SU(2)\) 格场上逐面分给四格胞，四轴比较时间层、两切片反射、斜坡补合和实中心的横向单位分割。另核 \(11\,172\) 组整步余数。
* 对称正核模型查 Schur 限制、两列真实边缘、压缩幂、\(256\) 个复倾斜、可逆乘积链的协方差以及 \(1\,215\) 个非重叠频带迹差。在两状态链上用有理数穷举 \(12\,288\) 对带权路径，直接求先加后截的积分。
* 反演三角窗，核对插值和 \(1\,080\) 个区间位置及宽度类别，另用 \(81\) 列独立构造的有限矩阵查 Gram 下端、正窗与幂下端。这组矩阵只用于检查谱估计的方向和常数。
* \(48\) 张六变量表直接求交换共同部分。\(237\) 组矩阵乘积分别用首根展开和整圈迹相乘，另枚举 \(196\) 个有理数正项，核对有符号和的零总质量与矩费用。用五个分数阶或整数阶门槛核对截断和优化。用 \(2\,560\) 组条件频率核查半圈差和移心总数的反向比较。
* 一轴例在 \(M=2,4,8,16,32\) 上核对有限域斜率、异或闭合、普通整数进位、偶数填充、热迹及交换次律，另以两小步有限矩阵核实实倾斜的正性。对照含四个 \(U(1)\) 平坦方向、一色与三色 Maxwell 两种长宽限序、固定形共形行列式、临界热宽及裸格高低频对。

Lean 4.32.0 用警告作错误，逐条打印并审查 160 条定理的公理依赖，只许标准三公理。包括有限加权截断二阶下端、倍频的两次旋转、区间三种宽度、有限行列和的 Gram 界、两侧非交换幂的首次插入、迹的两处交叉项、分数矩费用中所用的若干标量步骤及分位数反推。连续核、原 Wilson 前件、傅里叶反演与极限论证仍在正文，未声称由 Lean 核证。复算既不抽生产链，也不把有限对照的数值当作原场上的统计下端。

