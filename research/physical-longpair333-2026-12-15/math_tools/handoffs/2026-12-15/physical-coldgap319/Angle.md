# 压强差乘长边发散时，排除所有非中心高频峰

沿 [Spectrum §4](Spectrum.md) 的同史前件，另用 [#316 Mirror (2)](../physical-shearroot316/Mirror.md)、[#314 B5–7](../physical-farangle314/Angle.md) 与 [G1](../physical-farangle314/Grid.md)。不要求普通首值单重。记
\[
   Y=tT,\quad 1\le t\le M,\qquad x=1+v/T,\quad |v|\le V_0,
   \qquad N=(a-b)Y=\Delta Y,
\]
\[
  G_\theta(U)=e^{-aU}\left[
              \sum_i e^{x\mu_i(U)}e^{2\pi i\theta k_i(U)}-h\right].
\]
在 \(U\) 改长时，角度保持为同一**周数** \(\theta\)，热时间 \(x\) 不动。\(a\to1/m>0,\ b=P_{\rm unit}(\infty,\infty,1,1)\)。对任意固定 \(\epsilon>0\) 有
\[
 \boxed{\displaystyle
   \sup_{Y\,\operatorname{dist}(\theta,\mathbb Z)\ge 1+\epsilon}
                        |G_\theta(Y)|\le C e^{-cN}.}            \tag{A1}
\]
常数可依赖 \(m,M,V_0,\epsilon\)。这里不要求 \(N\gg\log Y\)。特别是 [Spectrum (14)](Spectrum.md) 的 \(\lambda_{\max}(J)<a_*\) 支路，(A1) 为 \(o(1)\)。有固定 \(\Delta>0\) 下端时是长边指数小。若 \(N=O(1)\)，[Spectrum (13)](Spectrum.md) 给固定非平凡有理角上严格正的剩余，(A1) 此时只提供常数上端。

## 1　保同一批纵整数的长边盘

存在固定 \(\rho>0\)，在 \(|U-Y|\le\rho Y\) 有
\[
       G_\theta \ \text{全纯},\qquad
       |G_\theta(U)|\le C \exp(C|\Im U|^2/Y).                    \tag{A2}
\]
常数对真实周数一致。先说明实段上
\[
 |Z(S,x)-h|+\sum_{k_i(S)\ne0}e^{x\mu_i(S)}\le C e^{aS}.
\]
第一项用 A277.2 沿长时积分及 \(A(x)=a+O(1/T)\)。若 \(S\ge T\)，直接有 \(h\le C e^{aS}\)。在 \(S<T\) 的小相对邻域，[#313 E1](../physical-plateau313/Exponential.md) 给全零且 \(|\mu|\le e^{-\sigma T}\) 的至少 \(h(1-e^{-\sigma T})\) 份，时长 \(x\) 后质量仍至少 \(h(1-Ce^{-\sigma T})\)。先取 \(\rho\) 小到 \(h e^{-\sigma T}\le C e^{aS}\)，相减即可。普通 \(e^{-aU}(Z(U,x)-h)\) 的复盘上端是常数，按 [Spectrum (6)](Spectrum.md) 的积分法在 \(a_*/4\) 截根，余部沿实轴积分后沿竖线再积分，固定次幂由间隙吸收。

另对
\(\sum_{k\ne0}(e^{2\pi i\theta k}-1)\sum_{k_i=k} e^{x\mu_i(U)}\)
用 [#318 (30)](../physical-peaklaw318/Moments.md) 的压缩证明。具体取模 \(Q\)，对所有非平凡纵角色的算子作直和，**不复制**，每行只乘模至多二的常系数。取 \(n=8\lceil Y\rceil\)，同一实径上四分之一热时的总迹至多 \(e^{CY}\)，因为 \(\log(2+h)=O(Y)\)。按 [#313 U3](../physical-plateau313/Return.md) 和 B5–7，有限压缩的 \(n/2\) 阶 Schatten 范数有统一上端。逐行复 Schur 三角化后，小对角元的总贡献乘回平移因子后至多 \(e^{-Y}\)。较大对角元用实径自伴及二阶余项，再对实点二次型作 Jensen，得到
\[
   \sum_{\xi\ne0}|Z_{[\xi]}(U,x)|
     \le e^{C|\Im U|^2/Y}
           \sum_{\xi\ne0}Z_{[\xi]}(\Re U,x)+e^{-Y} .
\]
热时 \(x\) 先取有理，在 U3 的步长参数用 \(n/x\)，再由实热时连续性和正规族取实数。沿整除链取 \(Q\) 趋无穷。对于有理角可令 \(Q\) 兼容它的分母，任意实角用最小代表相位，由实径绝对可和与正规族恢复。这样复盘上端没有未扣除的平凡行。证明用的是保纵整数的解析谱，实点逐根变化率的一阶界本身不给 (A2)。

## 2　整换基后保留余缝

令 \((p,q)=1,\ q\ge2,\ B=U|q\theta-p|,\ U/q>B\)，本节 \(U\) 为实数。有
\[
 \left|\sum_i e^{x\mu_i(U)}e^{2\pi i\theta k_i(U)}\right|
          \le e^{B A(qx)} Z(U/q-B,qx).                          \tag{A3}
\]
先取相容有理数据。旧周期 \(E=(x,U\theta),F=(0,U)\)。令 \(qj+pl=1\)，新两列 \(A=qE-pF,\ C=lE+jF\)，第一列为 \((qx,\pm B)\)。反射令其错位非负，第二列按需反号保持正定向。记 \(A=(X,B)\)。则 \(C-(0,U/q)\) 是 \(A\) 的有理倍，通常不能直接删去。

以 [#316 Mixed M5 前](../physical-shearroot316/Mixed.md) 的本原分层，在固定实有限面截断上，对 \(A\) 取商。任一正向步 \(C\) 的闭合是 \(\operatorname{Tr}(J^\alpha W^\ell)\)，\(J\) 为有限循环置换，与 \(W\) 交换，\(\ell=\det(A,C)/\gcd(A_1,A_2)\) 在格步单位下计。竖半步 \(D=(A+(0,U/q))/2\) 的推进层数为 \(\ell/2\)。两套共同三角化后，对 \(C\) 的单步迹取绝对值，至多为 \(D\) 的根的模平方和。也可将 \(C\) 与 \(2D\) 同乘公分母，比较全部倍数的闭合幂迹以认同非零根的模和代数重数。

正好能在 \(D\) 上用 Mirror (2)，宽度 \(X=qx\)，两半高度 \((U/q\mp B)/2\)。该有限格切割只需宽度可四分、各段偶步和两高度为正，不要求 \(B/X\) 小。右端为普通宽 \(qx\) 的 \(B\) 时算子范数乘 \(Z(U/q-B,qx)\)。后者和算子范数先用有限面截断的精确恒等式，范数按 Mirror §4 以上界 \(Z(k B,qx)^{1/k}\) 取限，固定物理层后才送整数 \(k\to\infty\)。当 \(B=0\) 直接换轴去酉缝。实数据先在相容有理长边和热时上取实角，用标记绝对可和，再在固定角上逼近实长边和热时，用 (A2) 的实径连续性及稍宽热时迹控制。整步闭合保留原格时间键和实际四体积减法。没有用错位列替掉整根周期。

## 3　长方形上端，避免在 \(N\) 缓慢发散时损失多项式

固定 \(\eta>0\)，当 \(u,w\ge1+\eta,\ uw\asymp Y\) 时有
\[
  |Z(u,w)-h|\le C
           \exp\{buw+(1-\kappa)\Delta uw\},\qquad \kappa>0 .    \tag{A4}
\]
不妨令 \(u\le w\)。对 \(u\) 在任一固定紧段，\(A(u)\le bu+\Delta/u\)，按 [Spectrum (6)](Spectrum.md) 的积分法保留高于 \(a_*u/4\) 的根，余项 \(C(1+w)^2 e^{a_*uw/4}\)，因 \(a\to a_*\) 可吸收。这就有 (A4)。

对较大 \(u\)，重做 [#313 Cold C5](../physical-plateau313/Cold.md) 的长边递推。令 \(H(w,u)=e^{-bwu}|Z(w,u)-h|\)。写 \(s=w/4,\ H_j=H(js,u)\)，则正二差给
\[
 H_4\le e^{s g(u)}(H_3+2e^{-bsu}H_2+e^{-2bsu}H_1)
                   +2e^{-bsu}H_3+e^{-2bsu}H_2 .
\]
每步换长边为它的 \(1/4,1/2,3/4\) 之一，再排序，至长边不超过四。始终短边至少一。沿任一路径，面积每步降至至多 \(3/4\)，长宽比之和至多 \(C(w/u+\log(2+uw))\)，由 C5 后的计算。故所有 \(s g(u)\) 的和至多 \(C\Delta(w/u+\log(2+uw))\)。其余乘数在 \(b\ge a_*/4\) 时总共至多
\(\prod(1+6 e^{-buw/4})\le C_m\)，按路径各自面积求积，反向至少几何增长。若 \(b<a_*/4\)，付 \(C\log(2+uw)\) 的对数损失，此时 \(\Delta\ge a_*/2\)。起始短边下限选足够大的固定常数，再取充分大的面积，即把全部损失压到 \(\Delta uw/2+O_m(1)\)。这证 (A4)。有界的 \(N\) 可直接由 (A2) 处理。

## 4　先把长度增加，再沿同一周数传回

固定下文网格上端 \(\alpha=(1+\epsilon/2)^{-1}\)，记 \(d=1/\alpha\)。以下两组角始终取 \((p,q)=1\)。只需考虑充分大的 \(N\)，且 \(N\le C_mY\)。下列两组角均有 \(|G_\theta(Y)|\le C e^{-cN}\)。

* 最简节点 \(\theta=p/q,\ 2\le q\le\lfloor\alpha Y\rfloor\)。
* 近邻 \(|Y(\theta-p/q)|\le d/q,\ 2\le q\le K\sqrt{Y/N}\)，其中 \(K\) 为任意预先固定常数。

在第一组令 \(Q=0\)，第二组令 \(Q=q\)。取 \(L=K_1 Q+\lambda N\)，\(K_1\) 充分大，\(\lambda>0\) 充分小。对 \(U\in[Y+L,Y+2L]\) 用 (A3)。第一组 \(B=0\)，第二组 \(B\le2d\) 且 \(U/q-B\to\infty\)。两组均有 \(qx,U/q-B\ge1+\eta\)（\(\eta\) 可依赖 \(\epsilon\)）。按 (A4) 及 \(A(qx)\le b qx+\Delta/(qx)\)，普通迹减平台后对 (A3) 的贡献除以 \(e^{aU}\) 至多
\[
 C\exp\big[-\kappa\Delta x U+a(x-1)U+B\Delta/(qx)\big]
                  \le C e^{-c_1 N}.
\]
平台和原来另扣的 \(h\) 至多给 \(C\exp(CQ-a L)\le C e^{-a\lambda N}\)，因为 \(h\le C e^{aT}\)。固定 \(\lambda\) 后，这个实段的上端为 \(C e^{-c_2\lambda N}\)，\(c_2>0\) 与小 \(\lambda\) 无关。

在 \(|U-Y|\le4L\) 用 (A2) 得模上端 \(C\exp(C L^2/Y)\)。在该盘去掉上述实段，中心处该段的调和测度为固定正数（缩放后是半径四的盘去掉 \([1,2]\)）。两常数估计给
\[
             |G_\theta(Y)|\le C\exp[-c_3\lambda N+C L^2/Y].
\]
用 \(L^2/Y\le 2K_1^2 K^2/N+2\lambda^2 N^2/Y\)，先取 \(\lambda\) 足够小，再取 \(N\) 足够大，整盘可落在 (A2) 内并吸收误差。指数率可与固定 \(K\) 无关，起始层和门槛可依赖它。这里的二次虚部费用至关重要。

## 5　可变尺度的实角插值

改用 [#314 Window R1–3](../physical-farangle314/Window.md) 的实圆坐标 \(s=Y\theta\)，周长 \(Y\)。取
\[
       n=\lfloor \delta N\rfloor,\quad
       H=\delta^{3/4}\sqrt{N/Y},\qquad
       J=\lceil C_0/H\rceil .
\]
\(\delta>0\) 足够小且固定。\(q\le J\) 的 \(d/q\) 邻域已由第 4 节覆盖，\(q=1\) 的区间被 (A1) 的几何条件排除。其余点距某只长 \(H\) 的区间至多 \(4H\)，该区间有 \(cHY\) 个第一组节点，间距至少 \(c/Y\)。

核实可变 \(H\) 的版本。取分母至 \(\lfloor\alpha Y\rfloor\) 的 Farey 网，含零点。删掉每个 \(q\le J\) 小分母点和左右相邻空隙。单侧长度至多
\[
             Y/[q(\lfloor\alpha Y\rfloor-q)]
                        \le d/q+C/Y .
\]
不同小分母点相距至少 \(Y/J^2\gtrsim_\delta N\)，故若所查点仍在删区内，只须移动 \(O(1/Y)\) 至删区外边界，再向外取长 \(H\) 的区间。对剩余空隙按较小分母所在的 \([B,2B)\) 分组，长度至多 \(C/B\)，该组端点间距至少 \(Y/(4B^2)\)。与所选区间相交的总长至多 \(C(1/B+HB/Y+1/Y)\)。在 \(J\le B\le c_0Y\) 上二进求和，取 \(C_0\) 大、\(c_0\) 小，因 \(\log Y/Y=o(H)\) 而总长小于 \(H/2\)。余下空隙长度至多 \(C/Y\)，给出要求的节点数。

从中等间隔按序选 \(n\) 个，因 \(n/(HY)\le C\delta^{1/4}\)，可使间距至少 \(cH/n\)。在 \(G_\theta(Y)\) 中截去 \(|k|\ge L_*=\zeta nY/H\)，平台留在零频。由 G1，截尾误差至多
\[
 C\exp[-c\min(L_*^2/Y^3,Y)]
                     \le C\exp[-c'\zeta^2\delta^{1/2}N],
\]
这里 \(e^{-aY}Z(Y,x)\le C\)，且 \(N/Y\) 有界。在 \(s\) 坐标对截断和作实插值，权绝对值和至多 \(C_4^n\)，第 \(n\) 阶余项至多 \(C(C_5\zeta)^n\)。前者用节点两侧阶乘积和，后者用频率上端 \(2\pi L_*/Y\) 及全部距离至多 \(5H\)。先定 \(\zeta\) 使 \(C_5\zeta<1/2\)，再定 \(\delta\) 使 \(\delta\log C_4\) 小于节点指数率和 \(c'\zeta^2\delta^{1/2}\) 的一半。第 4 节的 \(K\) 此时固定为 \(O(C_0\delta^{-3/4})\)。补回尾即证 (A1)。

## 6　余类、逐格差分和总变差

在 E1 的区间内删去 \(\lfloor h(1-e^{-\sigma T})\rfloor\) 份其中的真实全零近零根，右侧更远处不删。记余根为 \(\mathcal R\)，置
\[
 p_Y(k)=e^{-aY}\sum_{i\in\mathcal R:k_i=k}e^{\mu_i(Y)},\qquad
 \rho_Y=p_Y/\|p_Y\|_1,\quad R_i=2\pi k_i/(Y\sqrt T),\qquad V_i=\mu_i/T .
\]
必要时把 \(\rho_Y\) 也读成对应根上的概率。此处 \(\|p_Y\|_1\asymp 1\)，由 [#318 (3)](../physical-peaklaw318/Turn.md) 即得。对有界 \(v\) 复合权 \(e^{vV_i}\)，其仍以 \(e^{aY}\) 归一的 Fourier 变换与 \(G_\theta(Y)\) 相差至多 \(Ce^{-cT}\)。以下只需实 \(v\)。

令 \(Q\le Y/(1+2\epsilon)\)，对所有整数 \(r\) 和固定有界实 \(u,v\)，
\[
 \left|E_{\rho_Y}\left[(Q\mathbf1_{\{k\equiv r\bmod Q\}}-1)
                    e^{iuR+vV}\right]\right|
                    \le C Q e^{-cN}.                              \tag{A5}
\]
把 (A1) 用到 \(j/Q+u/(Y\sqrt T)\)，\(1\le j<Q\)，逐项相加即可。因而若 \(N\to\infty\)，任一固定模数的余类对 \((R,V)\) 联合极限均匀独立。对 \(Qe^{-cN}\to0\) 的增长模数，按实际余类概率归一也成立。这里对每个固定 \(u,v\) 可用同一 \(c\)，前因子和起始层允许依赖紧段。指数矩紧性见 [#318 (23)–(24)](../physical-peaklaw318/Energy.md)。该结论没有逐个热根条件化。

写 \(\nabla f(k)=f(k+1)-f(k)\)。对每个固定整数 \(j\ge0\)，
\[
       \|\nabla^j p_Y\|_\infty\le C_j(Y^{-j-1}+e^{-cN}).
                                                                    \tag{A6}
\]
按 Fourier 反演，内段积分长度 \(O(1/Y)\)，乘子模至多 \(C_j/Y^j\)，外段用 (A1)。若 \(N/\log Y\to\infty\)，还有
\[
        \|\nabla^j p_Y\|_1\le C_j Y^{-j},\qquad
        \|\rho_Y(\cdot+l)-\rho_Y\|_1\le C |l|/Y .                  \tag{A7}
\]
取固定光滑紧支撑 \(\psi\)，在 \(|s|\le1+\epsilon\) 等于一。周数主区间上取乘子 \(\psi(Y\theta)\)，其卷积核 \(K_Y(k)=Y^{-1}\widehat\psi(k/Y)\) 的 \(j\) 阶差分一范数至多 \(C_jY^{-j}\)。余项 \(p_Y-K_Y*p_Y\) 由 (A1) 逐格至多 \(Ce^{-cN}\)，在 \(|k|\le Y^3\) 可求和至小于任意固定负幂。其余部分用 G1 的 \(Y^3/2\) 尾和核的快速衰减即可，差分至多另付 \(2^j\)。若 \(R\) 的极限无原子，任一固定 \(C\) 下 \(|k-k_0|\le CY\) 的最大质量趋零，因这一窗对 \(R\) 的宽度趋零且分布紧。由核的逐点衰减可进一步得 \(\|\nabla^j p_Y\|_\infty=o(Y^{-j-1})\)。

## 7　高斯局部极限尚需控制的量

设原峰普通首根单重且有固定间隙。由 [#302 L2](../physical-peakturn302/Negative.md) 的单根解析式及 [下穿 (13)](../physical-peakturn302/Heat.md)，
\[
    A'(1)\le-a_*/3+o(1).
\]
确实在 \(Z(T,1)-h\) 留一份 \(e^{aT}\)，用 L2 对短时求导，长时导由普通谱留同一根，代入 (13) 后消去共同权。固定复盘令二阶导一致有界，故 [#313 R1](../physical-plateau313/Right.md) 成立。又 \(A(1+u)\ge b(1+u)\)，在固定小 \(u>0\) 得 \(\Delta\ge c>0\)。于是 (A1) 的外段指数小。由同页 R2、R6，删去 E1 平台后的 \(\Phi_T(\theta)=E_{\rho_T} e^{2\pi i k\theta}\) 在所有实角上皆为实且至少 \(-Ce^{-cT}\)。这是两角中只取纵角非零，R2 的浅带与所删的计重只差指数小的相对误差。

令 \(s_T=T^{3/2}/(2\pi)\)。假定另有 [#318 (2)](../physical-peaklaw318/Turn.md) 的 \(k/s_T\) 高斯极限方差 \(D_g>0\)，记其密度为 \(\varphi_{D_g}\)。则以下三句等价。
\[
 \begin{split}
  &\sup_{k\in\mathbb Z}|s_T\rho_T(k)-\varphi_{D_g}(k/s_T)|\longrightarrow0,\\
  &s_T\rho_T(0)\longrightarrow (2\pi D_g)^{-1/2},\\
  &\lim_{L\to\infty}\limsup_T
      s_T\int_{L/(2\pi s_T)\le|\theta|\le(1+\epsilon)/T}
                                      \Phi_T(\theta)\,d\theta=0 .
 \end{split}                                                       \tag{A8}
\]
第一句给第二句。反演零点时，\(|2\pi s_T\theta|\le L\) 部分按弱收敛趋向高斯 Fourier 积分，外段由 (A1) 指数小，这给第二句到第三句。因负部指数小，第三句也控制同段的绝对积分，连同高斯尾在反演中一致控制全部 \(k\)。这还给 \( \liminf s_T\rho_T(0)\ge(2\pi D_g)^{-1/2}\)。

(A8) 留下的频段是 \(T^{-3/2}\) 以上到 \(O(T^{-1})\) 之间。(A7) 给 \(o(T)\) 整数平移的总变差稳定，尚不足以控制 \(T^{3/2}\) 尺度的逐点误差。本稿没有证明 \(D_g>0\)、(A8) 的零点上端或 Wilson 质量隙，也没有用任意标量热模型充当同史反例。
