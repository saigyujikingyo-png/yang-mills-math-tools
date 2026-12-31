# 固定负带上的扭缝、能量带宽和硬窗

沿 [主稿](Short.md)，令 \(x\in[1-\delta_0,1]\)，\(\delta_0<1/16\) 固定足够小。写 \(Z_x=Z(T,x),\ U=\mu/T\)。由 [#302 Heat (13)](../physical-peakturn302/Heat.md) 和凸性，\(Z_x\ge Z_1\asymp_m X\)，且 \(T a_n=L+O_m(1)\)，\(a_n=A_n(1)\)。固定 \(0<d<D\)，\(D\) 足够大。这里的 \(d\) 可任意小而固定，包含 [S6–7](Project.md) 和 [T1](Tilt.md) 的目标带时留正余量。

## 1　只用更短时刻的非负筛选

存在 \(0\le F_T\le1\)，支撑在 \([-2D,-d/2]\)，在 \([-D,-d]\) 上至少 \(1-e^{-\kappa T}\)，使
\[
 \begin{aligned}
 \Phi_x(\theta,\psi,u)
    &=E_{p_x}\!\left[F_T(U)e^{iu\mu+
                             2\pi i(\theta k+\psi\cdot l)}\right],\\
 \sup_\psi|\Phi_x(b/p,\psi,u)|&\le e^{-\kappa T}                  \\
 &\begin{cases}
  2\le p\le(1+\epsilon)T,\ |u|\le r_0,\quad\text{或}\\
  2\le p,\ p(1+|u|)\le c_* T ,
 \end{cases}
 \end{aligned} \tag{S8}
\]
其中 \(b/p\) 最简，\(u\) 实，\(\epsilon,r_0,\kappa,c_*>0\) 均固定。另有
\[
 \sum_{\ell\in\mathbb Z^2}
   \left|E_{p_x}\!\left[{\bf1}_{l=\ell}F_T(U)e^{iu\mu+2\pi i b k/p}\right]\right|
       \le e^{-\kappa' T}.                                       \tag{S9}
\]
这给双横零单独一项的上端，另允许按任意横向整数集合取测试。筛选只用于证明，硬窗下端会撤去它。

**构造。** 改用 [#128 EX5–7](../physical-excess128/README.md) 的短时差分。这里没有要求 \(x=1\) 右侧首指数下降，没有把正或零带的热权并入负带。取常数 \(a>0\) 使 \(e^{ad/2}\ge16\)，令
\[
 r=e^{-2aD},\quad b_0=r e^{ad},\quad N=\lfloor T/(16a)\rfloor,\qquad
 Q(v)=\sum_{j\ge b_0N/2}^N {N\choose j}v^j(1-v)^{N-j}
                     =\sum_{j=0}^N c_j v^j,
 \quad F_T(U)={\bf1}_{[-2D,-d/2]}Q(r e^{-aU}).
\]
在 \([b_0,1]\) 上 \(1-Q\le e^{-b_0 N/8}\)，在 \([0,b_0/16]\) 上 \(Q\le e^{-b_0 N/4}\)，分别对二项变量用 \(e^{-J}\) 与 \(e^J\) 作 Markov。另有
\[
        \sum_j |c_j|r^j
    \le e^{-b_0 N/2}(1+(1+e)r)^N\le e^{-b_0N/4}.                   \tag{S10}
\]
这里先逐个展开 \((1-v)^{N-j}\)，再去符号，最后在 \(j\ge b_0N/2\) 上乘 \(e^{j-b_0N/2}\)。在 \(U<-2D\)，用 \(|Q(v)|\le(2v)^N\)，\(2r<1\)。可由 \(Z(T,x-1/2)\le e^{C T}\) 支付
\[
 E_{p_x}\big[|Q(r e^{-aU})|{\bf1}_{U<-2D}\big]
 \le e^{-2DT(1/2-aN/T)}Z(T,x-1/2)/Z_x\le e^{-T}.
\]
这里 \(D\) 在选择 \(a,r,N\) 前即可取得充分大。故对全部实 \(u,\theta,\psi\)
\[
 \Phi_x(\theta,\psi,u)=\frac1{Z_x}\sum_{j=0}^N c_j r^j
       Z^{\theta,\psi}(x-aj/T+iu;T)+O(e^{-\kappa_1 T}).           \tag{S11}
\]
若另乘 \(e^{z\mu}\)，\(|z|\le\rho\) 固定充分小，同式在右侧加 \(z\) 仍成立。确实负深尾只将 \(1/2-aN/T\) 再减 \(\rho\)，浅侧 \(U>-d/2\) 有 \(U\le A_n(T)/T\le a_n\) 由压强单调，最多损失 \(e^{C\rho T}\)。

## 2　保留 \(p\) 到略超过 \(T\)

对 \(y=x-aj/T+z\) 实、\(|z|\le\rho\)，令 \(s=T/p\)。按 [R6 前的整数换基](Twist.md)，对有理 \(\psi\) 先去掉新时间缝，再把新空间周期上的 \(p\psi\) 换作另一时间缝并去掉，得到
\[
       0\le Z^{b/p,\psi}(y;T)
          \le Z^{0,p\psi}(p y;s)\le Z(s,py).
\]
两次只对带正谱迹的酉平移取模。原盖格在每步都保留实际时间键和共同四体积，实角由标记绝对和取极限。若 \(p\le(1+\epsilon)T\)，两边均至少 \(1-\epsilon\)。置 \(u_0=\min(s,py)\)，\(v_0=\max(s,py)\)，则 \(u_0=O(\sqrt T)\)，且
\[
   |Z(s,py)-h_n|
       \le C(1+v_0)^2 e^{C u_0+v_0 A_n(u_0)}
       \le \exp\{Ta_n+C(\epsilon+\rho)T+O(\sqrt T)\}.             \tag{S12}
\]
首式从紧段短时沿 \(u_0\) 积分，再以 \(u_0\) 为空间长、从短时对 \(v_0\) 积分。起始割线与中心差由同样的短时外推上控，见 [SH5](../physical-shape127/README.md)。末式用 \(A_n(u_0)/u_0\le a_n+C\epsilon\)，由逐轴压强非增和一附近一致 Lipschitz 得到，且 \(u_0v_0=Ty\le T(1+\rho)\)。

先把 \(\epsilon,\rho\) 取小，使 S10 的固定指数吸收 S12 中的误差。于是 S11 另乘 \(e^{z\mu}\) 后在整个实直径 \(|z|\le\rho\) 上仍然指数小。该筛选迹为整函数，在 \(|z|\le\rho\) 上模至多 \(e^{2D\rho T}\)。上下半盘的两常数估计因而给 S8 第一行。具体在 \(z=iu\) 上半圆弧的调和测度为 \(4\arctan(|u|/\rho)/\pi\)，取 \(r_0>0\) 小即可。这里不把复平移当作真实正转移。

## 3　能量频带到 \(c_*T/p\)

逐项检查 [#143 CR3–9](../physical-curves143/README.md) 对 [R7](Twist.md) 的适用性。只用 \(y=x-aj/T\in[3/4,1]\)。记 \(V=1+|u|\)，\(W=8(V+3)\)，取 \(1\le\eta\le2\)。以同一斜空间、基本平移 \(U_0=(y,\psi)\) 的 \(c\) 次幂写 \(S_j^c\)，则
\[
 S_j^c(z)=Z^{h/d_0,g\psi}(g z;d_0 j\eta),\qquad
 g=(c,p),\quad d_0=p/g,\quad h(c/g)\equiv1\pmod {d_0}
\]
且 \(d_0=1\) 时 \(h=0\)。[复核](Audit.md) 说明整步及有限角色。对 \(\Re z=y'\ge1/4\)，两条普通实边都在同一正下端之上，面积为 \(pj\eta y'\)。与 S12 同一外推和 L7 给
\[
          |S_j^c(z)-h_n|\le C(1+|\Im z|)^2 e^{C p j y'} .
\]
这里普通虚时间竖线的二阶导用稍宽实段中心差，虚部是 \(g\Im z\)，因 \(g\le p\) 可吸收多项式。插缝与无缝的差只需同实时间的普通非零动量热权。此界对任意的 \(\psi\) 分母、\(c\) 一致。

对 \(U_0\) 的模 \(p\) 角色各取热幂和行列式。实底上有 \(1/j!\) 系数界，在矩形 \(1/4<\Re z<1/4+W,\ |\Im z|< W\) 有几何界，乘法常数暂可依赖层、\(p,W\)。用 CR4 的正弦屏障将左端点 1 改成 \(1/4\)，则在目标子矩形 \(1/2<\Re z<2,\ |\Im z|<V+1\) 上仍保留 \((j!)^{-\gamma}\)，\(\gamma\ge c/W\)。所以各行整函数阶至多 \(C W\)，乘积为总行。对总行的倒根 \(\lambda\) 有 \(|\lambda|\le e^{\eta A_n(py)}\)，因 \(c=0\) 时
\[
       |S_j^0(y+iu)|\le Z(j\eta,py)\le C_{n,p,y}e^{j\eta A_n(py)} .
\]
这给小圆内无零点。对 \(k>CW\)，幂和等于各行倒根的 \(k\) 次方和。由阶乘系数用 Jensen 给小根尾一致可和，有限群按围道延拓，从实径用唯一性。上述依赖分母的常数不再使用。

对总行的 \(f(\lambda)=\lambda^2(1-\lambda)^2\) 行列式，\(j\) 次幂和为 \(\sum_{b=0}^{2j}(-1)^b{2j\choose b}(S_{2j+b}^0-h_n)\)。在原矩形中，对数在辅助半径 \(e^{-C' p y'}\) 上有 \(C W^2\) 上端。实底上各 \(f\ge0\)，一次和给相同系数再除 \(j!\) 的上端。以 \(e^{-C' p j z}\) 消去实部增长，再用上述屏障，行列式系数至多 \(e^{CW^2+Cpj}(j!)^{-\gamma}\)。其倒根确为 \(f(\lambda)\)，可先将 \(1-w f(\lambda)\) 析成四个 \(1-b_i\lambda\)，乘四个总行后由对称性补上重合点。这一步只用总行，保证没有向每个角色另收费。

依 [CR6–7](../physical-curves143/README.md) 的 Jensen 估计，对半径 \(R\ge1\) 上的对数模用 \(CW^2+e^{CpW}R^{CW}\) 上控。对倒根按 \(|f|\ge1\) 与 \(2^{-j-1}\le|f|<2^{-j}\) 分段，在 \(2,2^{j+2}\) 上分别计数。取足够大偶数 \(M\asymp W\)，得到
\[
         \sum_\lambda |\lambda|^M |1-\lambda|^M\le e^{CpW}.
\]
故 \(S_k^c-h_n\) 的 \(M\) 阶前差在 \(k\ge M\) 时至多 \(e^{CpW+k\eta A_n(py)}\)，因各行仅乘单位相位。前 \(M\) 个初值从 \(k=M\) 起用粗界，逐次求和多付 \(\sum_{j\le M}{k\choose j}\le(ek/M)^M\)（\(k\ge2M\)）。取 \(k=\lfloor T/p\rfloor,\ \eta=T/(pk)\)，用实际逆元缝，得
\[
 |Z^{b/p,\psi}(y+iu;T)-h_n|
      \le \exp\{(T/p)A_n(py)+CpW+M\log(ek/M)\}.
\]
因 \(p y\ge1\)，首项至多 \(T y a_n\le T a_n\)。给定 S10 的正余量，取 \(c_*\) 小，\(pV\le c_*T\) 时 \(k\ge2M\)，额外两项和为 \(o_{c_*\downarrow0}(T)\) 一致成立。代回 S11 即得 S8 第二行。全程保留 \(x=1\)，不要求 \(A_n(1)-q_0\) 有正下端。

最后每个 \(\ell\) 的 Fourier 系数至多 \(e^{-\kappa T}\)，把 \(|\ell|_\infty\le\sqrt T\,e^{\kappa T/8}\) 的项直接相加，其余用 [R5](Transverse.md)，因为 \(0\le F_T\le1\)。得 S9。

## 4　读到两个横整数后仍隐藏长轴余类

令 \(d\nu=F_T(U)\,dp_x\) 为质量至多一的正测度。对 \(2\le Q\le c_*T/2\)，取 \(w_Q=2Q/(c_*T)\)，独立噪声 \(V_0\) 有概率密度 \(C\operatorname{sinc}^4(u/4)\)，\(\operatorname{sinc}(u)=\sin u/u\)。对 \(Q\le(1+\epsilon)T\) 也可取 \(w_Q=1/r_0\)。令 \(Y=\mu+w_Q V_0\)，有
\[
 \left\|\nu_{Y,l,k\bmod Q}
            -\nu_{Y,l}\otimes\operatorname{Unif}_Q\right\|_{\rm TV}
                                   \le e^{-c T}.                 \tag{S13}
\]
确实噪声特征函数支撑 \([-1,1]\)，先对每个纵余类反演再对横整数取一范，由 S9 得每个 \(Y\) 点的这一范至多 \(C e^{-\kappa'T}/w_Q\)。求和余类、多付 \(O(T)\) 个。对 \(|Y|\le e^{\kappa'T/4}\) 积分，余段由筛选的紧支撑和噪声尾 \(O(u^{-3})\) 支付。对精确 \(l=0\) 限制也可使用，除以总质量须保留其下端。特别在原峰 S6 可把 S13 除以 \(c_m/T\)。这一步对所有随机后处理成立。

## 5　共同硬窗的细度可由 \(Q/T\) 指定

在 \(x=1\) 令 \(\rho\) 为 \(\nu\) 的 \(\mu\) 边缘再限 \(l=0\)，\(\rho_{Q,r}\) 另限 \(k\equiv r\bmod Q\) 再乘 \(Q\)。也可将整个论证用于 \(x\) 左侧。取 \(h\le1\)、\(\zeta\in(0,1/100)\)，使 \(Q_{\max}\le c_2 \zeta^2 hT\)，\(Q_{\max}\ge2\)。则存在同一长度 \(h\) 的开窗 \(I\)，所有 \(Q\le Q_{\max},r\) 同时满足
\[
       \rho_{Q,r}(I)=(1+O(\zeta))\rho(I),
       \qquad \rho(I)\ge c_m h/T^2 .                             \tag{S14}
\]
这里先是筛选热权。按 S6，\(\rho\) 的总质量 \(\ge c_m/T\)，支撑长 \(O(T)\)。以宽 \(h/4\) 闭窗的质量上确界 \(M_h\) 计，\(M_h\ge c_m h/T^2\)，每宽 \(h\) 的窗至多 \(4M_h\)。取质量至少 \(M_h/2\) 的闭窗，其中心为 \(v\)。用 \(\operatorname{sinc}^4((\mu-w)/h)\) 及四次尾，每一只相同窗在 \(\rho_{Q,r}\) 下至多 \(CM_h\)，这里用 S8 的第二行和 Fourier 一范扣除 \(O(Qe^{-\kappa T})\)。

按 [R11a](Cells.md) 的端点平均，把宽 \(h\) 窗的中心在 \(v\pm h/8\) 中移动，令两端各 \(3\zeta h\) 邻域的 \(\rho\) 总质量至多 \(C\zeta M_h\)。扩缩端点各 \(\zeta h\)，分别与宽 \(\zeta^2 h\) 的归一 \(\operatorname{sinc}^4\) 核卷积。带宽至多 \(4/(\zeta^2 h)\)，Fourier 一范至多 \(C\zeta^{-2}\)，取 \(c_2\) 充分小使 S8 对各 \(Q\) 的非平凡角色可用。窗内上测试遗漏和窗外下测试误收均为 \(O(\zeta^3 M_h)\)，近处用积分尾 \(O(\zeta^3)\)，远处按宽 \(h\) 格求和 \(C\zeta^6 j^{-3}\)。原 \(\rho\) 两测试另有边界费用 \(C\zeta M_h\)。上述参数使 \(M_h,\zeta,h\) 均有多项式下端，故指数误差可吸收。宽窗仍包含原闭窗，即证 S14。两端可各扰动 \(\zeta h/2\)。撤去筛选因子只保留下端，原概率在每个余类上至少 \(c_m h/(Q T^2)\)，取 \(T\) 大时窗在 \([-3DT,-dT/3]\) 内。没有在过渡带上宣布撤筛后仍有相对等分。

在 [T1 左段](Tilt.md) 的 \(x\in G_n\) 上，\(p_x\) 有 \(1-T^{-6}\) 的质量在 \(Tv\pm C\sqrt{T\log T}\)，该区间在固定筛选核心内部。于是 \(M_h\ge c h/(T^{3/2}\sqrt{\log T})\)，所选闭窗必在这段外扩一以内。S14 在此可完全撤筛，按 [R12–13](Cells.md) 还原原热概率和整数计数，窗宽 \(h=o(1)\) 时两种量的相对误差为 \(O(\zeta+h)\)。因此原 R13 可用 \(h=T^{-1+\gamma}\)，\(\zeta=T^{-\gamma/4}\)，\(Q_{\max}\le c_2 T^{\gamma/2}\)，任意固定 \(0<\gamma<1\)。这给共同窗和分母之间的可选数量关系。没有给每一只预设格同样的相对界。
