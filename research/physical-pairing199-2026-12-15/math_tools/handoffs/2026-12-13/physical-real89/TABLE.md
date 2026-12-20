# 两个真实周期上的有限分箱检验

固定同一 \(G\)、同一原历史、同一 \(p,N,z\) 与同一套原核。所有矩形均采用裸作用 \(B_{N,p}(z)\)。时间 \(s=2b\)，横截面 \(\mathbf T\) 的体积 \(V=T_1T_2T_3\)，各边及 \(s\) 属于 [PLANES](PLANES.md) 的 \(\mathscr D\)。\(q\ge4\) 是偶数。记
\[
               S(s)=\log\operatorname{Tr} K_s
\]
为按真实 Gauss 转移最大特征值归一的普通热对数迹。下文的 \(z\) 只有取 \(\bar\beta\) 时才用于原指定支撑相。第 1–5 节只用两个真实周期 \(s,qb\)，局部核保持原样。

## 1　原转移上的基本不等式

记 \(I_s\) 为 \(s\) 圆上两张对径原空间片的互信息。取 \(f\) 为长度 \(b\) 的弧上的任意有界实读数。可使用内部局部随机数及实际粗场，要求整个读取锥留在弧内，不同弧不共享随机数。令 \(f_1,\ldots,f_q\) 为长圆 \(qb\) 上连续的 \(q\) 条弧中同一读数的交替正反拷贝。每次弧反射包括原场方向。则
\[
 \boxed{\qquad
  (1-2/q)\,S(s)
       \le I_s-2\mathbb E_s f+
                 \frac2q\log\mathbb E_{qb}\exp\Big(\sum_{j=1}^q f_j\Big).
       \qquad}                                                    \tag{T1}
\]
特别地，这一式没有粗层代替原转移的误差。

证明。写 \(Z=e^{S(s)}\)，对径原片的联合密度 \(p(x,y)=K_b(x,y)^2/Z\)，单片密度为 \(\pi\)。令 \(A=K_b\,\mathbb E_{\rm bridge}(e^f\mid x,y)\)，乘法为逐点。反向复制给 \(A^*\)。用单位向量 \(\sqrt\pi\) 在两端作测试，按 \(p\) 及原桥 Jensen，
\[
 \begin{split}
  \log\|A\|_{\rm op}
   &\ge \log\langle\sqrt\pi,A\sqrt\pi\rangle\\
   &=\log\mathbb E_s\exp\!\left[
                f+\tfrac12 S(s)-\tfrac12\log\frac{p(X,Y)}{\pi(X)\pi(Y)}
                            \right]\\
   &\ge \mathbb E_s f+\tfrac12 S(s)-\tfrac12 I_s .
 \end{split}
\]
另一方面
\[
   q\log\|A\|_{\rm op}
   \le \log\operatorname{Tr}(AA^*)^{q/2}
   = S(qb)+\log\mathbb E_{qb}e^{\sum f_j}.
\]
用 \(S(qb)\le S(s)\) 即得 (T1)。在原片可读时，对数似然的一半
\(f=\tfrac12\log[p/(\pi\pi)]\)
使第一组不等式全为等号。这是因为 \(A/\sqrt Z\) 恰为按 \(\pi\) 对称化的条件概率算子，范数为一。下面将这个读数放到固定层有限格分箱上。

## 2　有限层表和线性体积误差

取足够大的固定 \(\ell\)，\(N>\ell\)。在每条 \(b\) 弧内的两端各退 \(v>0\)，在余下长度
\(a=b-2v\) 的两端取宽 \(2\rho_\ell\) 的两个 \(X_\ell\) 粗带 \(C,D\)。取 \(v\) 为 \(1/d_\ell\) 的整倍数，\(3\rho_\ell\le v\le4\rho_\ell\)，使两带的完整读取锥均在原弧内部。按 [PLANES](PLANES.md) 的 (P5)，锥的附加半宽为 \(o(\rho_\ell)\)。根格平移及反射均对齐。将每条粗边变量按群内弦距直径 \(\le\xi\) 的有限 Borel 分割分箱，丢弃 Haar 零测格。记带的两个分箱号为 \(U,W\)，其在短圆的概率表、单边缘和互信息记作 \(B_{ij},u_i,w_j,I_B\)。概率全为正。长圆上记交替正反读取的对应编号为 \(U_j,W_j\)。

存在统一误差
\[
   \alpha=C_{s,v_0}V\left[E_\ell+
           \kappa b_{\ell+1}\,d_\ell^4\rho_\ell\,\xi\right],\qquad
   \zeta=C_{s,v_0}V\,v,                                           \tag{T2}
\]
其中 \(v_0\) 给各长度的共同网格 \(4/d_{v_0}\)。若 \(s,\mathbf T\) 均在这个网格且各有固定正下端，(T2) 的第一常数可与三个横长无关。\(E_\ell\) 是 (P1) 的可和尾。可沿用 [UV (U2)–(U3)](../../2026-12-12/physical-axis84/UV.md) 同时缩短所有壳，把它和 \(\rho_\ell\) 都取成 \(\le C b_\ell^A/d_\ell\)，\(A\) 为固定有限次数。下文只需要二者趋零。

具体地，令 \(X,Y\) 为与 \(C,D\) 同中心的两张顶层原片，间距为 \(a\)，取 \(P\) 为 \((X,C;Y,D)\) 联合律，\(Q=P_{XC}P_{YD}\)，\(J=I_P(X,C:Y,D)\)。则
\[
          0\le J-I_B\le \alpha,\qquad
          0\le J-I(X:Y)\le\zeta,\qquad
                       I_s\le I(X:Y).                            \tag{T3}
\]
前两项先用 (P4)、(P5)。第一项每层只按 \(O(V r_h^{-3})\) 批付款。第二项用 (Q1) 控制 \(a,b\) 附近的差商，均按体积计。第三项由 [DROP (A36)–(A37)](../../2026-12-12/physical-audit84/DROP.md) 的互信息对称凸性。

再核实分箱损失。最后一步 (P7) 对任意给定的细场和标签都是独立边噪声。所读粗带至多 \(C V d_\ell^4\rho_\ell\) 根边，单边价 \(s_G\) 的弦距 Lipschitz 常数一。故联合密度对数在每个乘积箱内振幅不超过 (T2) 第二项对应费用，混合仍满足这个振幅界。用箱内均匀分布提升分箱表，联合律对提升律的散度至多该费用。减去两边缘的非负散度，恰得 \(I(C:D)-I_B\)。这一论证不要求最小箱概率的倒数。

## 3　实际有限检验

给定 \(M>0\)，只从短圆的概率制作
\[
  R_{ij}=\sqrt{\frac{B_{ij}}{u_i w_j}},\quad
  F_{ij}=\min(e^M,R_{ij}),\quad
  L_M=\sum_{ij} B_{ij}\Big[\log\frac{B_{ij}}{u_i w_j}-2M\Big]_+ .
\]
再到长圆读取一次
\[
                G_M=\mathbb E_{qb}\prod_{j=1}^{q} F_{U_j W_j}.
\]
两项均只用普通矩形上的有限层有限表。由 (T1) 取 \(f=\log F_{UW}\) 和 (T3)，得
\[
 \boxed{\quad
     S(s)\le {\cal U}:=
         \frac{\alpha+L_M+(2/q)\log G_M}{1-2/q}.
         \quad}                                                   \tag{T4}
\]
更一般地可用任意固定正矩阵 \(F\)，把 \(L_M\) 换成
\(I_B-2\sum B_{ij}\log F_{ij}\)。也可数值优化该凸上界，变量为 \(\log F_{ij}\)。原式 (T4) 的截顶矩阵只是保证极限精度的一种选择。上述**充分条件**没有把粗近似误差乘以 \(e^{S(s)}\)。实际概率、样本数及大矩阵求和仍可能极难控制。

另一种读法是用 \(s\) 圆的表作为目标，考虑长圆真实分箱序列的任意改律，使 \(q\) 处编号对的平均边缘等于 \(B\)。记对长圆原律的最小相对熵为 \(D_*\)。则
\[
       (1-2/q) S(s)\le I_B+\alpha-2D_*/q.                       \tag{T5}
\]
事实上固定 \(\log F\) 的界取下确界即给 (T5)。有限维证明如下。所有 \(q\) 组带不交，最后一次边噪声使全表均严格正。独立取 \(q\) 份 \(B\) 是严格正的可行点。熵极小者存在且无零格，否则沿向严格正可行点的方向导数为 \(-\infty\)。一阶驻定给密度比为各位置同一 \(F\) 的乘积再归一，代回即得对偶等式。要证明热压小，(T5) 需要的是这笔熵的**下端**，任一试探 \(F\) 即给一个下端。它和把短圆若干弧搬到原盒的熵上端作用相反。

## 4　这个检验在每个固定真实矩形上可任意紧

对任意 \(\varepsilon>0\)，可依次取 \(M\)、偶数 \(q\)、\(\ell\) 足够大，\(\xi\) 足够小，使所有 \(N>\ell\) 和允许的 \(p,z\) 同时满足
\[
                        S(s)\le{\cal U}\le S(s)+\varepsilon .     \tag{T6}
\]
这里固定 \(s,\mathbf T\)。本节证明不需假设实际转移已有正隙，也不用 [WINDOW](WINDOW.md) 的比值一致可积性。

写
\[
  L=\frac{dP}{dQ},\quad L_{XY}=\frac{p_a(X,Y)}{\pi(X)\pi(Y)},\quad
  L_{UW}=\frac{B_{UW}}{u_Uw_W},\qquad
  p_a(x,y)=K_a(x,y)K_{s-a}(x,y)/Z .
\]
两个部分似然分别是相应坐标上的 \(Q\) 条件平均。因此
\[
  D(P\Vert L_{UW}Q)=J-I_B,\qquad D(P\Vert L_{XY}Q)=J-I(X:Y).
\]
任意两概率 \(P,P'\) 满足
\(\mathbb E_P|\log(dP/dP')|\le D+\sqrt{2D}\)，其中 \(D=D(P\Vert P')\)。的确，负部期望至多为两概率的半个 \(L^1\) 距离，再用 Pinsker。取
\[
       r_*(x,y)=\frac{K_{s-a}(x,y)}
                           {\sqrt{Z\pi(x)\pi(y)}} .
\]
于是
\[
 \begin{split}
 \mathbb E_s|\log L_{UW}-2\log r_*(X,Y)|
   &\le \Delta:=\alpha+\sqrt{2\alpha}+\zeta+\sqrt{2\zeta}+\eta ,\\
 \eta&=Z^{-1}\big(\|K_a\|_2+\|K_{s-a}\|_2\big)\|K_a-K_{s-a}\|_2
                          \le C_{s,\mathbf T}\,v.                 \tag{T7}
 \end{split}
\]
最后差项是 \(\mathbb E_{p_a}|\log(K_a/K_{s-a})|\)，用正数
\(xy|\log(x/y)|\le(x+y)|x-y|\) 和 Cauchy 即得。谱上对 \(e^{-tE}\) 取导，以更短固定时间 (Q1) 支配 Hilbert–Schmidt 范数，给末行。此处 \(\eta\) 的常数可依赖固定体积。

正定核给 \(K_{s-a}(x,y)\le\sqrt{K_{s-a}(x,x)K_{s-a}(y,y)}\)。按两端各自的 \(\pi\) 用 Cauchy，得
\[
       \mathbb E_{p_a} r_*\le e^{S(s-a)-S(s)/2},\qquad
       L_M\le\Delta+2e^{S(s-a)-S(s)/2-M}.                         \tag{T8}
\]
对弧核 \(A_F=K_b\,\mathbb E_{\rm bridge}F_{UW}\)，另记 \(A_*\) 为用
\(\min(e^M,r_*(X,Y))\) 取代 \(F\) 的弧核。二者都在同一 \(b\) 弧上。对称短圆两条弧长度相等，因此桥中 Jensen 给
\[
 \begin{split}
 \|A_F-A_*\|_2^2
     &\le Z\mathbb E_s |F_{UW}-\min(e^M,r_*(X,Y))|^2
                    \le Z e^{2M}\Delta ,\\
 \|A_F\|_2^2&\le Z e^{2M},\qquad
                         \|A_*\|_{\rm op}\le\sqrt Z.              \tag{T9}
 \end{split}
\]
首行第二步用截顶指数 Lipschitz 常数 \(e^M\) 和其值域直径 \(e^M\)。末式的证明是先取消 \(r_*\) 的截顶。这只会逐点放大非负核，故不会减小算子范数。取消后所得算子恰为
\[
        \sqrt Z\,K_v
           \left(\frac{p_a(x,y)}{\sqrt{\pi(x)\pi(y)}}\right) K_v ,
\]
中间为归一对称条件概率核，三者均为收缩。

由 (T9) 先估两个 Hilbert–Schmidt 因子，剩余 \(q-2\) 个按算子范数估，除以 \(\exp S(qb)\ge1\)，得
\[
           G_M\le Z^{q/2}e^{2M}(1+e^M\sqrt\Delta)^{q-2}.
\]
连同 (T8) 即得
\[
 0\le {\cal U}-S(s)
   \le \frac{\alpha+\Delta+2e^{S(s-a)-S(s)/2-M}
                          +(2S(s)+4M)/q}{1-2/q}
                        +2\log(1+e^M\sqrt\Delta).                \tag{T10}
\]
由 (Q1) 给固定矩形所需的统一热上端，再按本节所列顺序选参数，得到 (T6)。若追求反向的任意紧逼，(T10) 的截顶和分箱精度会随体积变坏。不能把 (T6) 解读为在增大体积中有一致的有限字母算法。

## 5　送入共同质量阈值和低温密度

现在令 \(z=\bar\beta\)，\(T_1=T_2=T_3=T\)。对原指定盒序列的每个 \(p\)，按 [WINDOW](WINDOW.md) 先取全部 \(N\to\infty\)。固定层两只矩形的有限表有唯一极限，最后一步噪声下端保证每个保留格仍严格正。故可将 (T4) 直接用于极限表，记为 \(\mathcal U_p\)。

* 若存在固定的 \(s,T,q,\ell,\xi,M,K\) 使
  \[
      m=T/s\ge2^{19}K^{7/3},\quad K\ge1,\qquad
                    \liminf_{p\ {\rm 沿指定提取}}\mathcal U_p
                                      \le\log K,                 \tag{T11}
  \]
  就有每个指定支撑相的 \(T\Delta_\lambda\ge24K^{1/3}\)。取实现下极限的子列，再提取第二层普通热表，(T4) 给
  \(Z_0(s;T^3)\le K\)。原提取的指定相关和支撑相不变，应用 [VARIABLE (61)](../physical-angle88/VARIABLE.md)。若只考察更一般的任一正矩阵试探或 (T5)，条件相同。
* 反过来若某一第二层形状表严格满足
  \(Z_0(s;T^3)<K,\ T/s>2^{19}K^{7/3}\)，先按普通热表连续性取附近可对齐的 \(s,T\)，再用 (T6) 吃掉小于严格余量的误差。于是有一组固定检验通过。这里反推的是**有严格短迹余量**，未从一个未知大小的正隙反推短迹余量。
* 对 \(T>s\)，还可直接用 [RECTANGLES (X3)](../../2026-12-12/physical-thermal85/RECTANGLES.md) 得
  \[
     e_{p,N}(s)=s\left[p_{\infty,p,N}(s)-p_{\infty,p,N}\right]
                       \le\frac{\mathcal U}{(T-s)^3}.              \tag{T12}
  \]
  在 \(s\) 固定时，先任意增大 \(T\) 再依 (T6) 在每个这样的有限盒上选参数，可对任意精度从上逼近该无限空间热压密度。原 (Q13) 的 \(O(s/T)\) 误差对 \(p,N\) 一致，故对每个固定精度可先固定 \(T\)、检验层和箱，再取任一原细化极限。

这个推导不要求无穷空间有唯一 Gibbs 态。(T11) 涉及两只真实矩形上固定物理层的联合读数，仍要控制原历史的第二层下极限。一个有限 \(N,p\) 的数值计算本身不能证明 (T11)。

## 6　另一个只用一只短圆、一个试向量的条件

这条较短的检验往往要更高的概率精度。在 \(s\) 圆恰好对径的位置取两条粗带及其分箱，记概率表 \(B^0\)，取逐项平方根 \(H^0_{ij}=\sqrt{B^0_{ij}}\)。令 \(\alpha_0\) 为 (T2) 在这两条带上的上端。则对任意非负 Euclid 单位向量 \(h,k\)，有
\[
                  e^{-S(s)/2}\ge h^{\mathsf T}H^0 k-\sqrt{\alpha_0}.
                                                                    \tag{T13}
\]
证明。对径版本的 \(P,Q\) 同上。令 \(\mathcal H\) 是联合密度 \(\sqrt{dP}\) 在 \((X,C)\) 和 \((Y,D)\) 上的核，参考为对应乘积 Haar。因 \(D(P\Vert L_{UW}Q)\le\alpha_0\)，有
\(\|\mathcal H-\sqrt{d(L_{UW}Q)}\|_2\le\sqrt{\alpha_0}\)。
第二个核正是 \(H^0\) 两端各乘对应的箱内联合条件密度平方根所作等距提升。另一方面 \(s_1(\mathcal H)\le s_1(\sqrt{p_{XY}})=e^{-S(s)/2}\)，逐 \(x,y\) 对被消去的 \(c,d\) 做 Cauchy 即得。这里仅用 (P4)，无需反向带宽费用。

于是把 (T11) 中的下极限条件改为
\[
             \limsup_{p\ {\rm 沿指定提取}}
                    h^{\mathsf T} H^0_p k
                          \ \ge K^{-1/2}+\sqrt{\alpha_0}
\]
也足够。若某个第二层短迹有严格余量，(P5) 与 (T3) 给反向的算子范数近似，先取足够薄的带和小箱，再沿同一子列用有限维紧性固定 \(h,k\)，即可通过这一检验。向量允许取非负有理坐标后再归一。

