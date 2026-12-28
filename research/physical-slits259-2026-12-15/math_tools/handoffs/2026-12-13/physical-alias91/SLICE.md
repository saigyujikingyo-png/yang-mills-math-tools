# 只留一个斜空间周长的粗频率证明

常用的 [LINES (22)](../physical-seed89/LINES.md) 借助斜空间改变长度时的解析支、斜缝整数和斜支振幅变差。本页给一个独立替代。只需 [DIAGONAL 第一节](../physical-shift87/DIAGONAL.md) 的有限格斜正转移，斜空间周长固定为 2。每份斜时间缝在做高阶差时完全固定。无需斜空间标记，甚至不需要把带缝的斜转移谱从有限格取限。

普通表仍有联合整数标记，沿实形状用 [LABELS (3)](../physical-shift87/LABELS.md) 的实支导数界。若从 Wilson 原格出发，普通整数性仍引用 [INTEGER](../physical-shift87/INTEGER.md) 和 [DIAGONAL (4)](../physical-shift87/DIAGONAL.md)，其中也只用斜正转移和在固定斜空间上的时间变化。

**引理。** 取空间立方边长为单位，\(K=\mathscr Z(1/m)\)，\(L=\log m\)，\(q=\lfloor m/64\rfloor\)。在 \(\log K\le m/1024,\ E\le 240mL^2\) 下，每个能量为 \(E\) 的普通坐标标记 \(n\) 满足
\[
              \log(2+|n|)\le7(\log K+\log m+E/q)                 \tag{D1}
\]
对绝对充分大的 \(m\) 成立。这里的能量和对数热迹范围覆盖本目录全部使用。较精确的粗频率幂次并非所需。

## 一、同一个斜空间和同一道斜缝的多次普通读法

固定另两根普通边为 1，按 \(t,x\) 两轴同趋无穷的面积密度做共同减法。令 \(U=1/q\)，在 \(0\le w\le1/16\) 上定义
\[
 \begin{split}
  \phi(w)&=\frac1{2q(1-w)}-\frac1q,\\
  q_j&=q+j,\qquad t_j=1/q_j,\qquad h_j=t_j+2\phi(w),\\
  U_j&=2t_j+2\phi(w),\qquad x_j=q_j U_j,\qquad
                      \theta_j=h_j/x_j .
 \end{split}                                                     \tag{D2}
\]
对任意整数 \(0\le j\le q/8\)，旧时间和空间格基是 \((t_j,h_j),(0,x_j)\)。改用 \(t+x,x-t\) 两轴，得 \((U_j,2\phi),(x_j,x_j)\)。第二根减去 \(q_j\) 倍第一根后是 \((0,2)\)。所以对有理 \(w\) 有
\[
 G_j(w):=\sum_i e^{t_j(B(x_j)-E_i(x_j))}
                          e^{2\pi i n_i\theta_j}
             = D_{\phi(w)}(U_j,2).                               \tag{D3}
\]
面积为 \(t_j x_j=U_j\)，每只盒都减去同一密度乘自己的面积。式中右端只表示有限格读法的极限，在下节中只对有理 \(w\) 取共同格点。关键是 \(j\) 改变时斜时间缝 \(\phi(w)\) 不变。

具体地，写 \(\lambda_j=j/q\)，则
\[
 x_j=\frac{1-\lambda_j+2\lambda_j w}{1-w},\quad
 \theta_j=\frac{1-1/x_j}{q_j},\quad
 \theta_0=\frac{w}{q},\qquad
 \theta'_j=\frac{1}{q(1-\lambda_j+2\lambda_j w)^2},\qquad
 \theta''_j=\frac{-4 j}{q^2(1-\lambda_j+2\lambda_j w)^3}.        \tag{D4}
\]
因此第零项相位线性，其他各项保留曲率。还有 \(7/8\le x_j\le16/15,\ |x'_j|\le2,\ 7U/9\le U_j\le16U/15\)。

## 二、沿唯一的斜时间变量作高阶外推

在同一个斜空间 \(V=2\) 上，未扭斜时间取 \(s=U/2,2U\)。因 \(2/s\) 为整数，沿原坐标读成时间 \(s/2\)、空间 2 的带缝普通矩形。具体地，两根为 \((s/2,s/2),(-1,1)\)，第二根加 \(2/s\) 倍第一根得 \((0,2)\)。按普通矩形去缝，并用 [ROOTS (R2)](../../2026-12-12/physical-thermal85/ROOTS.md) 从 1 到 2 取 \(\tau=1/m\) 比较，
\[
                        D(U/2,2),D(2U,2)\ll K .
\]
因两处普通时间至少 \(16/m\)，且 \(U B(\tau)\ll1\)，上端绝对。这个估计不需要在斜空间方向做内插。

固定有理 \(w\) 和有限 \(j\) 组，用各周期的共同倍数逼近，同奇偶斜层按原有限格取偶步。沿提取可统一微调单位长度。在一个有限格上固定该斜空间和该平移，按斜正转移的非零谱作实幂插值。每项是 \(\chi e^{vr}\)，其中 \(v\) 是斜时间，\(r\) 是包含面积减法的实指数，平移酉性给 \(|\chi|\le1\)。对 \(7U/9\le v\le16U/15\)，分别按 \(r\) 的正负取端点，有
\[
     |r|^N e^{vr}
       \le N!(4/U)^N\big(e^{(U/2)r}+e^{2Ur}\big).
\]
这是因为 \(v\) 到两端的距离都至少 \(U/4\)。在这一段上可逐项求导，\(N\) 阶导数绝对值由两份未扭端点迹上控。取极限只需这两份迹各自的普通矩形上端。可对实部和虚部分开插值。

取 \(1\le N\le q/8\)，在 \(U_1,\ldots,U_N\) 用 Lagrange 多项式读 \(U_0\)。因为 \(U_0-U_j=2j/[q(q+j)]\) 与 \(w\) 无关，各基函数在 \(U_0\) 的值和余项满足
\[
 \begin{split}
 b_j&=(-1)^{j-1}{N\choose j}(1+j/q)^{N-1},
        \qquad \sum_{j=1}^N|b_j|\le 2^N e^{N/8},\\
 \left|G_0(w)-\sum_{j=1}^N b_j G_j(w)\right|
       &\le C K\,(8/q)^N N!\ \le C' K N e^{-N}.                 \tag{D5}
 \end{split}
\]
末步用 \(\sum_{j=1}^N\log j\le N\log N-N+1+\log N\)。先完成有限格估计，再取普通表极限。两层提取下所有有限参数先固定。实轴连续性只需左边这些普通表的级数，所以 (D5) 由有理 \(w\) 推到全部实 \(w\)。无须对任何斜角作解析延拓。

## 三、在普通轴上分离一个标记

记 \(a_{i,j}(w)=e^{t_j(B(x_j)-E_i(x_j))}\)。由 (D4) 的范围及实支导数界，
\[
         \sup_{j,w}\sum_i
             \big(a_{i,j}(w)+|a'_{i,j}(w)|\big)\ll K .           \tag{D6}
\]
确实 \(B(\tau)\le(1-\tau)^{-1}\log K\)，\(\tau=1/m\)，\(t_j\asymp1/m\)，\(t_j\ge 50/m\)。比较 \(x_j\) 与 1 的比率至多 2，半时间足以使整迹 \(O(K)\)。对数导数上端是 \(C t_j[B(\tau)-B(x_j)+E_i(x_j)]\)，由半时间支付即可。交点用实支直和。

固定目标 \(n\ne0\)，写 \(\beta=E/q\)，
\[
        R=\log K+\log m+\beta,\quad
        N=\lceil 3R/2\rceil,\quad
        b=e^{-\beta}/(mK).
\]
因 \(q\ge m/65,\ \beta\le15600 L^2\)，在引理范围内对充分大 \(m\) 确有 \(N\le q/8\)。对 (D5) 乘 \((1-w/b)e^{-2\pi i n w/q}\)，在 \(0\le w\le b\) 积分并取实部。左侧主项 \(G_0\) 的各振幅先冻结在 \(w=0\)，代价 \(O(K b^2)\)。对每个标记，冻结后的余弦积分为
\[
      \int_0^b(1-w/b)\cos(\omega w)\,dw
                 =\frac{1-\cos(\omega b)}{b\omega^2}\ge0 ,
\]
零频值为 \(b/2\)。目标自身贡献至少 \(b e^{-\beta}/2\)。振幅冻结误差除以 \(b e^{-\beta}\) 为 \(O(1/m)\)，插值余项除以同一数为 \(O(K N e^{-N+\beta})=o(1)\)。

第 \(j\ge1\) 项的相位除去 \(2\pi\) 是
\(\Phi(w)=n_i\theta_j(w)-nw/q\)。若 \(|n_i|<|n|/2\)，由 (D4) 有 \(|\Phi'|\ge(1-32/49)|n|/q\)，且导数单调。否则 \(|\Phi''|\ge2|n|/q^2\)，符号固定。任一子区间上的指数积分模长都至多 \(C q/\sqrt{|n|}\)。后一情形只须先删去 \(|\Phi'|\le\sqrt{|n|}/q\) 的区间，其长至多 \(q/\sqrt{|n|}\)，在剩余两段分部积分。用 (D6) 付振幅总变差，线性帐篷因子的总变差只是一。故
\[
       b e^{-\beta}\ \ll\ K\,2^N e^{N/8}\,q/\sqrt{|n|}.
\]
取对数并代入 \(b\) 得
\[
 \log|n|\le O(1)+4R+2(\log2+1/8)N
                   \le O(1)+6.5R .
\]
因 \(R\ge\log m\)，放宽即得 (D1)。这里需要的是某一条真实能级的正整数贡献。单给一族允许任意小正权的测度，冻结后的余弦下端没有这一项。

## 四、接入本目录其余证明

* 在 \(K\le m^2,\ E\le m\log m\) 时有 \(\log(2+|n|)\le476L\)，故 [SHEAR (A3)](SHEAR.md) 用指数 480，(A8) 前改用 \(\lceil490\log_2m\rceil\) 步即可。
* 在 [ACTIVE (B3)](ACTIVE.md) 的范围内，可用 \(\log(2+|n|)\le C L_{\rm tot}\)，其中 \(L_{\rm tot}=\log(mK)\)。第二上端改为 \(m/128\)，因 \(7/1024<1/128\)。可选素数对数总和扣除后仍至少 \(m/128\)，(B1) 不变。
* 在 [SHARP](SHARP.md) 中，最大所需能窗 \(8m\log m/r\le240m\log^2 m\)，故粗频率直接用 (D1)。无需第 87 轮 SECOND 的斜支定理、CHIRP 的斜空间导数、第 89 轮 TIGHT、RADIAL 或第 90 轮 THERMOMETER。
