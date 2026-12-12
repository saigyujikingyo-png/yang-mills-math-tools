# 原方环上任意长度的斜弧

本页保持十月普通 Wilson 作用、同一群和完整 Gauss 投影。长度以物理单位记。\(R\in4\mathbb N,\ a^{-1}\in\mathbb N\)。在 \(x,t\) 两轴倾斜，另外两轴维持周期 \(R\)。实际样品始终来自原方环。辅助斜环只进入迹上界。各步取 \(h=2a\)，不要求 \(R/h\) 含任何额外因子。

## 1　正密度斜片与扭转

沿[第 59 轮的穿面分割](../innovations59/DIAGONAL.md)取
\[
          u=x+t,\qquad v=(x-t)/2\pmod R.
\]
在一张 \(u\) 片上保留另外两向的片内边。每个 \(xt\) 面若跨越此片，拆成在片上有相同起终点的两条二步路径 \(C,D\)。记其酉表示矩阵的实化为 \(c,d\)，实内积取实迹除以表示维数，故 \(|c|=|d|=1\)。对独立的标准实高斯 \(\xi\) 有
\[
       e^{-\beta+\beta c\cdot d}=
           \int e^{\sqrt\beta\,c\cdot\xi-\beta}
                e^{\sqrt\beta\,d\cdot\xi-\beta}\,d\gamma(\xi).
                                                                    \tag{1}
\]
这样把原面权作成正密度分解。给定实际原场后，额外变量独立取均值 \(\sqrt\beta(c+d)\)、单位协方差的高斯。所有 \(\xi\) 和片内边构成增广真片 \(X_u\)，参照为积高斯乘积 Haar。条件于两张增广真片，两个开臂独立。上述分割正好涵盖全部穿面，片内面权仍两边各取平方根。机械地只保留片内链接不会给出这个独立性。

镜面 \((x,t)\mapsto (l-t,l-x)\) 保持 \(v\)，反转 \(u\)，交换 \(C,D\)。故由偶片到奇片和从奇片到偶片的空传递互为伴随，\(u\) 每进一步 \(h\) 的核是非负自伴且逐点正的迹类核。指数线性高斯因子的有限二矩保证一步分块是 Hilbert–Schmidt。取每物理单位对数 Perron 值 \(\lambda\)，归一后写 \(K_b\)，\(b/h\) 正整数。斜带源按真实路径积入核，幅度一时其模逐点至多 \(K_b\)。令 \(P\) 表示 \(v\) 方向半周期平移，连高斯坐标也须平移。\(P^2=I\)，\(P\) 与空传递可交换。设
\[
 Z_D(b)=\operatorname{Tr} K_b,\quad Z_T=\operatorname{Tr} P K_R,
 \qquad \Gamma=\log Z_D(R)-\log Z_T\ge0.
\]
原方环沿 \(u\) 走一周时 \(v\) 恰好改变半个周期，故原归一量为 \(Z_T\)。不假定 \(Z_T\ge1\)。穿面高斯的引入没有改变任一原场边缘。

## 2　改变切向周期而不改变法向长度

写 \(F_\square(b,R)\) 为两轴长 \(b,R\) 的普通未归一对数配分。令 \(F_D(2s,L)\) 为周期向量
\((s,s),(L,-L)\) 的未归一对数配分。固定 \(s\) 而改变 \(L\) 时，另两轴仍为 \(R\)。有
\[
      \boxed{\quad F_D(2s,R)\le 2F_\square(s,R),\qquad
                      s/a\in\mathbb N,\quad s\le R .\quad}         \tag{2}
\]
只用物理尺度远大于格距的 \(s\)，以免极短周期的面记数约定。

确切地，改用 \(x-t\) 作法向，切向由 \((s,s)\) 指定，故 \(L\mapsto F_D(2s,L)\) 是同一非负自伴斜转移在长度 \(2L\) 的对数迹，沿格点凸。取 \(m=\lfloor R/s\rfloor\)，以 \(ms,(m+1)s\) 对 \(R\) 作线性插值。对这两个端点都令 \(L=ks\)，则周期组可换基成
\((s,s),(0,2L)\)。沿 \(x\) 作普通转移，闭合时的 \(t\) 平移为酉算子，去掉它给 \(F_D(2s,L)\le F_\square(s,2L)\)。因 \(2L\ge R\)，换到 \(t\) 轴后用正谱的 \(\ell^p\) 单调性，
\[
             F_\square(s,2L)\le (2L/R) F_\square(s,R).
\]
插值给 (2)。在 \(s\nmid R\) 时，不能直接在原 \(R\) 上声称存在上述 \((0,2R)\) 周期。这里插值的两个端点只为比较配分，不把原观测搬到新盒。

设普通轴 Perron 归一后 \(S(b)=\log Z(b)\)。令
\(\mathcal E_b=\log Z_D(b)-\log Z_T\)。若 \(b\in h\mathbb N,\ b\le R\)，由 (2) 和
\(R\lambda\le F_D(R,R)=F_\square(R,R)+\Gamma\) 得
\[
 0\le \mathcal E_b
       \le 2S(b/2)-(b/R)S(R)+(1-b/R)\Gamma
       \le 4S(b/2).                                               \tag{3}
\]
最后用 \(0\le\Gamma\le 2S(R/2)-S(R)\)，亦即 (2) 的 \(s=R/2\) 端点。所有裸的线性体积项已经消去。

## 3　真正扭转的弧信息

令
\[
 \pi(x)=K_R(x,Px)/Z_T,\quad \psi=\sqrt\pi,\quad
 p_b(x,y)=K_b(x,y)K_{R-b}(y,Px)/Z_T,\quad
 L_b=E_{p_b}\log\frac{K_b(x,y)}{\psi(x)\psi(y)},\quad
 g_b=L_b-\log Z_T.
\]
此处 \(x,y\) 是完整斜片状态。物理路径沿未回绕的片坐标读到 \(y\)，在补弧回到 \(Px\)。每条弧单独选坐标，跨闭合缝时同步平移 \(P\)。\(p_b\) 的两边缘都是 \(\pi\)，\(p_{R-b}\) 是 \((y,Px)\) 的律。有限格核由紧群积分和线性高斯指数构成，所有非空弧核的对数都有常数加两端高斯坐标线性绝对值的上界和相反下界，故以下平均有限。

对于 \(0<b<R\) 有
\[
 \begin{split}
   0\le g_b&\le\mathcal E_b,\\
   g_b&\le \mathcal E_{2b}+\mathcal E_{R-b}\le8S(b)
                            \qquad (b\le R/3).
 \end{split}                                                       \tag{4}
\]
第一行左端用 \(p_b\) 对 \(\psi(x)K_{R-b}(y,Px)\psi(y)\) 的相对熵，参照质量至多一。右端用 \(K_b(x,y)\le\sqrt{K_b(x,x)K_b(y,y)}\) 和边缘 Jensen。第二行用 \(p_b\) 对逐点平方 \(K_b^2/Z_D(2b)\) 的相对熵。该式给 \(L_b\le\log Z_D(2b)+L_{R-b}-\log Z_T\)。再用 (3)。这一步的补弧必须读成 \((y,Px)\)。

和[普通轴条件费用](../dual-innovation60/PRESSURE.md)一样，三片密度直接给
\[
    I(X_0;X_b\mid X_{-l})=g_b-g_{l+b}-g_{R-l},
        \qquad b,l>0,\quad b+l<R .                                \tag{5}
\]
例如条件独立积中涉及 \(K_{R-l}\) 和 \(K_{l+b}\)，前者以 \(P X_{-l}\) 为终点，另一个沿未绕回的方向取值。取两边的期望即可。由 (5)，\(g_b\) 随 \(b\) 非增。长度 \(R-b\) 的整条开弧到以 \(\psi\) 作两端权的 Markov 参照之相对熵至多 \(g_b\)，因为未归一参照总质量至多一。因此 \(g_b\) 同时支付真实切片的终端条件信息和反向漂移。

## 4　原相邻两片不必另有非负谱

取 \(\ell=h\lfloor R/(4h)\rfloor\)。以下先在给定 \(R\) 的一组细格上假定 \(\mathcal E_\ell\le C_R\)，允许上端随 \(R\) 任意增长。由 (3) 可用普通 \(S(R/10)\) 的相应上端代替。取
\[
 \omega_l(x,x',y)=K_l(y,x)\, K_h(x,x')\, K_{R-l-h}(x',Py)/Z_T,
            \qquad \ell\le l<R-\ell .
\]
以 \(H^2(\mu,\nu)=\int(\sqrt{d\mu}-\sqrt{d\nu})^2\) 记 Hellinger 平方，\(\omega_l^\top\) 对调 \(x,x'\)。则
\[
          \sum_l H^2(\omega_l,\omega_l^\top)
                       \le 8 g_\ell+o_R(1).                        \tag{6}
\]
证明。相邻边缘
\(\nu(x,x')=K_h(x,x')K_{R-h}(x',Px)/Z_T\) 对称。\(PK_{R-h}\) 未必正定，故不据此断言 \(\nu/\pi\) 谱非负。记 \(D_l^+=I(y;x'\mid x),\ D_l^-=I(y;x\mid x')\)。由 (5) 后的开链比较及链式法则，按顺序和反向分别有 \(\sum_l D_l^\pm\le g_\ell\)。反向从 \(Py\) 出发，互信息在可逆重标后不变。

在 \(\nu(dx,dx')\,dy\) 上，\(\sqrt{\omega_l/\nu}\) 到 \(\sqrt{p_l(y,x)/\pi(x)}\) 的平方距离至多 \(D_l^+\)。对调后到 \(\sqrt{p_{l+h}(y,x)/\pi(x)}\) 的平方距离至多 \(D_l^-\)。两中间点的距离恰为 \(H(p_l,p_{l+h})\)。

下面说明后一项至多 \(C_R h\)。对长度至少 \(\ell-h\) 的非负空核，在长度正负一个固定小区间内，取一阶至三阶导与核本身的逐点绝对值包络 \(J\)。由一维 Sobolev 配合谱演算，\(\|J\|_{\rm HS}/\sqrt{Z_T}\le C_R\)。可保留 \(\ell/2\) 的传播给 Hilbert–Schmidt 范数，其平方经归一后为 \(e^{\mathcal E_\ell}\)。对 \(K(x,y)\) 在格点的非负性用[离散 Glaeser 估计](../dual-innovation60/SHIFT.md)第 2 节，得
\[
             |\sqrt{K_{l+h}}-\sqrt{K_l}|\le C h\sqrt J.
\]
若两核值均低于 \(h^2J\) 直接成立，否则用较大值处向下选若干格的 Taylor 上端再除以较大平方根。逐点平方后乘另一个空核、积分、用 Hilbert–Schmidt Cauchy 和 \(Z_T\) 归一。再对补弧同做一次，得 \(H(p_l,p_{l+h})\le C_R h\)，带 \(P\) 的核只作变量替换。

合并三段距离，
\[
    H^2(\omega_l,\omega_l^\top)\le
           4(D_l^++D_l^-)+2 C_R^2 h^2 .
\]
在固定物理长度上求和即得 (6)。该论证绕开了相邻真实转移的谱假设，但仍用到空传递的正谱和长幂导数。
