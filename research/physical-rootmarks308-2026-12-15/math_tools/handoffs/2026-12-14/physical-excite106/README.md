# 远离首根的编号数和稀疏子列的面积判据

使用[同轮独立核查](../physical-areaaudit106/README.md) §1、§4、§5 及其[原相接口](../physical-roofaudit100/BRIDGE.md)。只要求 \(X_nJ_n=O(1)\)。**不要求** \(b_n\to0\)，也不需要第 92 轮的首次接触检验。对任意固定 \(x,Y,Z>0\)，令
\[
 D_n=Z_n(4x;x,Y,Z)-Z_n(2x;2x,Y,Z).
\]
若没有严格有限初值，则 §2–4 的两盒比较给出
\[
 \boxed{\quad W_n+\log^+(1/D_n)
       \ \le C X_n^{8/15}\log^{8/3}(eX_n).\quad}                 \tag{E1}
\]
§5–7 再用多层半移和第二个非负多项式，得到更强的
\[
 \boxed{\quad W_n+\log^+(1/D_n)
     \ \le C X_n^{8/17}\log^{40/17}(eX_n).\quad}                  \tag{E1+}
\]
因此 [FILTER (40)](../physical-dilate106/FILTER.md) 的指数可以取**任意 \(\sigma>8/17\)**。也可直接用 (E1+) 右侧去掉常数后的分母，要求相应比值上极限无穷。分母中的 \(X_n\) 可换成 \(n+1\)。在这些充分条件下，同一原运行的所有指定支撑相共用一个正隙。本文未证明只在子列上有 \(D_n\to0\) 就足够，亦未排除无界的 \(W(u)\) 从峰值回落。

## 1　记号及纸面输入

保留同一张第二层 Wilson 实表、全 Gauss 谱、整数动量、中心和全部重数。每个有限物理前缀先对齐辅助形状及有理缝，按原加细、扩盒的次序共同取极限。以下变动的时长和尺度均在所得表上选。取 \(u_n=2^nu_0\) 为第 \(n\) 层长度单位，写
\[
 Z_n(t;S)=\sum_i e^{t\lambda_i(S)},\qquad
 \lambda_i(S)=a_n(S)-w_i(S),\quad
 a_n(S)=u_n^4\operatorname{vol}(S)P(\infty,u_n S),\quad
 K_n(t;S)=e^{-ta_n(S)} Z_n(t;S).
\]
这里 \(w_i=u_n E_i(u_nS)\ge0\)，\(w_1=0\)，普通迹 \(Z_n\) 只减去公共四体积项。\(P\) 是对应的压强。省略 \(S\) 时在以下定义里取 \(S_*=(4,8,32)\)，
\[
 X_n=K_n(1)^2/K_n(2),\quad
 J_n=\tfrac12\log[K_n(1)K_n(32)]-\log K_n(33/2),\qquad
 h_n=K_n(1)\,[K_n(1)/K_n(32)]^{1/31}.
\]
单位立方上 \(b_n=a_n(1,1,1)\)，\(W_n\) 为至少一个动量分量为奇的最低 \(w_i\)。假设没有严格初值，暂省第 \(n\) 层下标并置
\[
 h=h_n,\quad b=b_n,\quad W=W_n,\qquad L=\log(eh)\ge1.
\]
以下常数允许依赖实表、绝对费用上界及固定形状。

* 由独立核查 §1 的 [伸长稿 (4)–(5)](../physical-additive106/README.md)，\(h\asymp X_n,\ h\ge1,\ |h_{n+1}-h_n|\le C,\ h_n=O(n+1)\)。任意正紧形状盒上 \(Z_n=h_n+O(1)\)，\(0\le a_n\le C\)，所有非零动量的 \(\sum e^{-tw_i}=O(1)\)。一阶时间导数为 \(O(1)\)，由稍大时间段上的凸性得出。
* 对任意空间轴的真实半移亏量 \(H(t;S)=2e^{ta_n(S)}\sum_{m_i\ {\rm odd}}e^{-tw_i(S)}\ge0\)，其中 \(m_i\) 只取该轴。把一根空间边 \(s\) 加倍，
\[
 Z_n(t;s,Y',Z')-Z_n(t/2;2s,Y',Z')
  =H(s;t,Y',Z')-H(t/2;2s,Y',Z').                                \tag{E2}
\]
这是[半移换轴](../../2026-12-13/physical-shear86/SEAM.md)及普通换轴，右边两项均保留真实余缝。
* 置
\[
 \alpha_i=e^{\lambda_i(1,1,1)},\qquad
 \beta_i=e^{\lambda_i(2,2,2)/8},\qquad
 F(T)=\sum_i\beta_i^T=Z_n(T/8;2,2,2).
\]
独立核查 §4–5 的 (F)、(H)、(I)、(K) 给出
\[
 \begin{gathered}
 c h^{-9}\le b\le C,\quad \alpha_1=e^b,\quad
 \beta_i\le e^{3b/4},\quad W\le C h^2 L,\quad D_n\ge e^{-C(1+W)},\\
 \left|\sum_i\alpha_i^T-\sum_i\beta_i^T\right|
       \le C(h+C)\exp(CT-cW/T)\qquad(T\ge16).                     \tag{E3}
 \end{gathered}
\]
最后一行对**实** \(T\) 成立，来自三次 (E2) 和保标记横轴比较。\(D_n\) 的下端用同格斜向正转移和四分之一缝。这里的粗多项式界仅用于 \(\log(1/b),\log(1+W)=O(L)\) 和短时间不越过初始尺度。

## 2　向长时间走时只用下端

对 \(T\ge1\)，有
\[
                     F(T)\ge h-C(1+\log T)e^{bT}.                 \tag{E4}
\]
当 \(T\le16\) 用紧盒。其余从空间 \((2,2,2)\) 开始，每轮将三边各加倍一次，保持四体积 \(T\)。设轮初空间为 \((r,r,r)\)，直到第一次 \(r^4\ge T\) 停止。每个执行的轮次有 \(r^4<T\)。在 (E2) 舍掉第一份非负亏量，第二份的空间边都在 \([r,2r]\)，时间至少 \(T/(8r^3)>r/8\)。用 \(r u_n\) 作单位后，所有非零标记在时间 \(1/8\) 的真空归一热权有统一上端，较长时间亦然。真空乘子由四体积固定和压强逐轴非增至多为 \(e^{bT}\)。因此每步只损失 \(C e^{bT}\)。末形状在其本层的时间为 \(T/r^4\in(1/16,1]\)，普通迹为 \(h+O(1+\log T)\)。合并得 (E4)。

令
\[
    K=h^{1/3}L^{2/3},\qquad \tau=\min\{1,b(h/L)^{2/3}\}.
\]
本页的斜体 \(K\) 单独作参数，带下标的 \(K_n(t;S)\) 仍指真空归一迹。由 (E4) 有
\[
                  \#\{i:-1\le\log\beta_i<-\tau\}\le C K.          \tag{E5}
\]
若 \(\tau=1\) 区间为空。否则取 \(T=1+1/\tau\)，此时 \(bT\le C\)，\(\log T\le C L\)。每根所计编号给 \(F(1)-F(T)\) 至少 \(e^{-1}(1-e^{-1})\)，其余 \(\beta_i\le1\) 项均非负。全部 \(\beta_i>1\) 的负贡献绝对值至多
\[
        F(1)(e^{3b/(4\tau)}-1)\le C h b/\tau=C K .
\]
由 \(F(1)=h+O(1)\)、(E4) 和 \(L\le K\) 得 (E5)。这里要保留正原指数的贡献。

## 3　向短时间走时只用上端

可限于 \(W\ge C_0 L^2\)，否则 (E1) 已成立。取充分大的固定 \(A\)，再把 \(C_0\) 加大，置
\[
              \delta=A W^{-1/4}\le1/2.
\]
则
\[
                           F(\delta)\le h+C L .                  \tag{E6}
\]
以下给出全部伸缩费用。

先证在 \(S\in[r/2,r]^3\)，\(0<r\le2\)，\(r u_n/4\ge u_0\) 时，任一奇标记的能量满足
\[
                    w_i(S)\ge c r^3 W-C/r.                      \tag{E7}
\]
从 \(S\) 沿[联合标记支](../../2026-12-13/physical-seed89/PLANES.md)逐轴改到单位立方。每一步的[横轴界 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md) 取左端 \(r/4\)，倍率至多 \(C/r\)。第 \(j\) 步 \(j=1,2,3\) 的两根旁观边乘积至多 \(r^{3-j}\)。由压强逐轴非增及边长 \(r/4\) 的立方首指数在其本层有界，
\[
       a_n(r/4;Y',Z')\le C r^{-3}Y' Z'\le C r^{-j}.
\]
这里 \(a_n(r/4;Y',Z')\) 表示空间 \((r/4,Y',Z')\) 的首指数。每步给 \(w_{\rm new}\le(C/r)(w_{\rm old}+C r^{-j})\)，三次合成 \(W\le C r^{-3}w_i(S)+C r^{-4}\)，即 (E7)。

从 \(F(\delta)\) 的空间 \((2,2,2)\) 出发，每轮将三边各减半一次，保持四体积 \(\delta\)，在首次 \(r^4\le\delta\) 停止。轮初空间边为 \(r\)。在执行的轮次中 \(\delta<r^4\)，每步减半前的时间 \(t\in[\delta/r^3,4\delta/r^3]\)，空间 \(S\in[r/2,r]^3\)。将 (E2) 反向使用，
\[
       Z_{\rm old}\le Z_{\rm new}+H(t;S).
\]
只需要控制**减半前**的奇热权。按 (E3)，\(\delta\) 至少为 \(1/(n+1)\) 的某固定正幂乘常数，故充分晚时所有下列小盒均在初始尺度以上。对 \(t/2\) 的普通迹有
\[
           Z_n(t/2;S)\le(h+C L)\exp(C\delta^{-3}).               \tag{E8}
\]
确实，取边长 \(a=\min(t/2,r/2)\) 的四维等边小盒。\(a\ge c\delta/r^3\)，初始迹为 \(h+O(1+|\log a|)=h+O(L)\)。每根边伸长时，对数配分的增量至多增加的四体积乘 \(C a^{-4}\)，由首指数和压强单调性。末四体积为 \(\delta/2\)，故总费用至多 \(C\delta a^{-4}\le C r^{12}\delta^{-3}\le C'\delta^{-3}\)。

由 (E7)、\(a_n(S)\le C/r\) 和 \(t/r\le4\)，留一半时间取最低根，
\[
 \begin{split}
  H(t;S)&\le 2\exp[C-cW\delta]\, Z_n(t/2;S)\\
        &\le C(h+C L)\exp[C\delta^{-3}-cW\delta].
 \end{split}
\]
选 \(A\) 充分大使指数至多 \(-c'W^{3/4}\)。由 \(W\ge C_0 L^2\)，各步损失有统一上端。末盒时间在其本层属于 \([1,16)\)，总共 \(O(1+|\log\delta|)=O(L)\) 步，得到 (E6)。

利用凸性的切线余量，(E6) 立即给
\[
             \#\{i:-1/\delta\le\log\beta_i\le-1\}\le C L.        \tag{E9}
\]
确实 \(F(\delta)-F(1)-(\delta-1)F'(1)\le C L\)，每项非负。记 \(v=-\log\beta_i\in[1,1/\delta]\)，对应项为
\[
      e^{-\delta v}\big[1-(1+(1-\delta)v)e^{-(1-\delta)v}\big]
      \ge e^{-1}(1-\tfrac32e^{-1/2})>0.
\]
采用切线消去以后，(E9) 没有 \(hb\) 项。

## 4　只在剩余短区间作切比雪夫分离

用新变量 \(z=e^{\delta\lambda}\)。写
\[
 A_* = e^{\delta b},\quad B=e^{3\delta b/4},\quad a=e^{-\delta\tau},
 \quad z_i=\beta_i^\delta,\qquad I=\{i:e^{-1}\le z_i<a\}.
\]
由 (E5)、(E9)，\(|I|\le C K\)。设 \(R(z)=(2z-a-B)/(B-a)\)，\(k=\lceil C_1K\rceil\)。用第一类切比雪夫多项式 \(\mathsf T_k\) 构造
\[
 Q(z)=
  \left(\frac{\mathsf T_k(R(z))}{\mathsf T_k(R(A_*))}\right)^2
  \prod_{i\in I}\left(\frac{z-z_i}{A_*-z_i}\right)^2,\qquad
 P(z)=(z/A_*)^m Q(z).
\]
取 \(m\) 为稍后选择的正整数。\(P\) 在非负轴非负，\(P(A_*)=1\)。在 \([a,B]\) 上，每个乘积因子的模至多一，且
\[
 \operatorname{arcosh}R(A_*)\ge c\sqrt{b/(b+\tau)}
                  \ge c'(L/h)^{1/3}.
\]
这是因为 \(R(A_*)-1=2(A_*-B)/(B-a)\)，\(A_*-B\ge\delta b/4\)，\(B-a\le C\delta(b+\tau)\)。因此取 \(C_1\) 足够大，利用 \(\sum z_i=F(\delta)\le h+C L\) 及 \((z_i/A_*)^m\le z_i\)，得
\[
                   \sum_{z_i\ge a} P(z_i)\le1/4.
\]
在 \(I\) 上逐项为零。

系数绝对和满足
\[
                 \|Q\|_1\le \exp(C_2 K L),\qquad
                 \deg Q\le C_2 K.                               \tag{E10}
\]
确实 \(B-a\ge c\delta\tau\)，每个 \(A_*-z_i\ge c\delta\tau\)，且 \(\log(1/(\delta\tau))=O(L)\) 由 (E3) 得到。对切比雪夫部分用 \(\mathsf T_{j+1}=2R\mathsf T_j-\mathsf T_{j-1}\)，分母至少一。再用 (E5)、(E9) 即得 (E10)。令
\[
            m=\lceil 16/\delta\rceil+\lceil C_3 K L\rceil .
\]
取固定 \(C_3\) 充分大，则
\[
       \sum_{z_i<e^{-1}}P(z_i)
            \le \exp(C_2 K L+1-m)\sum_i z_i\le1/4 .
\]
因此两组迹的多项式差至少 \(1/2\)。若 \(P=\sum_j c_j z^j\)，所有非零项对应的真实时间满足
\[
       16\le\delta j\le T_* = 17+C_4\delta K L,\qquad
                     \sum_j|c_j|\le e^{C_2 K L}.
\]
代入 (E3) 的实时间版本，
\[
 \tfrac12\le\sum_i [P(\alpha_i^\delta)-P(\beta_i^\delta)]
      \le C(h+C)e^{C_2 K L+C T_*-cW/T_*}.
\]
取对数得 \(W\le C K L(1+\delta K L)\)。由 \(\delta=A W^{-1/4}\)，分 \(W\le 2C K L\) 及相反情形即得
\[
                        W\le C'(K L)^{8/5}
                          = C'h^{8/15}L^{8/3}.
\]
结合 (E3) 得 (E1)。若把 \(D_n\) 换成 \(\log[Z_n(4x;x,Y,Z)/Z_n(2x;2x,Y,Z)]\)，只额外增加 \(O(L)\) 的对数损失，两份固定形状原迹均为 \(h+O(1)\)。

## 5　把同体积比较延长到 \(M\) 倍边长

以下证明 (E1+)。反设有一列
\[
                 W/(h^{8/17}L^{40/17})\to\infty .
\]
取二的幂 \(M\) 使 \(M^8\le W<(2M)^8\)。由 (E3) 和反设，\(M\to\infty\)，\(L\asymp\log M\)。记
\[
 B_r(T)=Z_n(T/r^3;r,r,r),\quad
 p_r=a_n(r,r,r)/r^3,\quad
 \lambda_i=\lambda_i(1,1,1),\quad \mu_i=\lambda_i(M,M,M)/M^3.
\]
于是 \(B_1(T)=\sum e^{T\lambda_i}, B_M(T)=\sum e^{T\mu_i}\)。由[压强 (P3)](../../2026-12-12/physical-thermal85/PRESSURE.md)，
\[
          p_M\le3 b/M^2,\qquad p_M\le C/M^4 .                    \tag{E11}
\]
第一式依次放开三条长为 \(M\) 的边，每步先按 (P3) 缩到 1，剩余边用压强单调，每步至多 \(b/M^2\)。第二式用相应本层立方首指数上端。另有
\[
                         b\le C L^2/W
\]
由 [FILTER §1](../physical-dilate106/FILTER.md) 直接得到。该步只使用 (E3) 的整数时长和在 \([0,e^{3b/4}]\) 上的切比雪夫分离，未用该页 §2 的放大定理。

对某个充分小的固定 \(\epsilon>0\)，有
\[
 \begin{array}{ll}
 |B_1(T)-B_M(T)|\le e^{-c M^5}
       & (M^3\le T\le 2M^3),\\
 |B_1(T)-B_M(T)|\le e^{-c_\epsilon M^4}
       & (\epsilon M^4\le T\le 2\epsilon M^4).
 \end{array}                                                       \tag{E12}
\]
证明沿 \(r=2^j,\ 0\le j<\log_2 M\) 比较 \(B_r,B_{2r}\)。先说明当任意三个空间长度 \(l_j\ge1/4\) 且体积为 \(V\) 时，全部奇标记满足
\[
                         w_i\ge cW/V-C V .                       \tag{E13}
\]
沿标记支逐轴改到 1，左端固定 \(1/8\)。第 \(j\) 轴的倍率至多 \(C l_j\)。沿途旁观面积至多 \(C V\)，故加项的原上端 \(a_n(1/8;Y',Z')\le C V\)。合成得 \(W\le C V(w_i+C V)\)。各长度下端固定使每一部分倍率乘积也至多 \(C V\)。

在 (E2) 的三步中，每份亏量的时间记为 \(s\)，空间体积为 \(V=T/s\)。第一份的时间为 \(r\)，第二份的时间至少 \(T/(8r^3)\)。两种 \(T\) 区间下，全部时间、空间长度均至少 \(1/4\)，第二个区间只需 \(M\) 充分大。把一半时间交给 (E13)，剩下一半用固定边长 \(1/8\) 的小盒逐轴伸长，连同原首指数费用有
\[
       H(s;S)\le C(h+C)\exp(CT-cW s^2/T)
        \le C(h+C)\exp\left(CT-c' W
                    \min\{1/T,T/M^6\}\right).                   \tag{E14}
\]
这给第一个区间的 \(e^{-c M^5}\)。第二个区间当 \(M\) 充分大时最小项是 \(1/T\)，取 \(\epsilon\) 使 \(2C\epsilon<c'/(4\epsilon)\) 即可。两种情形的 \(O(\log M)\) 步数和 \(h+C\) 由 \(L=O(\log M)\) 吸收。此处须保留 \(s^2/T\) 中的体积因子。

## 6　两张表各自需要消掉的编号

重取参数
\[
 d=(\epsilon M^4)^{-1},\quad
 K_*=(h/M^2)^{1/3}L^{2/3},\qquad
 \tau_*=\min\{d,b(h/(M^2L))^{2/3}\},\qquad
 \delta=A W^{-1/4}.
\]
由 (E3)、§5 的 \(b\) 上端及反设，
\[
              L\le K_*,\qquad K_* L=o(M^5),\qquad b=o(d).
                                                                    \tag{E15}
\]
中间一式立方后恰用 \(h L^5=o(M^{17})\)。短时间上端 (E6) 的证明从 \(r=1\) 开始同样给 \(B_1(\delta)\le h+C L\)。下面只需要
\[
 \begin{aligned}
     I_1&=\{i:-1/\delta\le\lambda_i<-d\},& |I_1|&\le C L,\\
     I_M&=\{i:-M^{-3}\le\mu_i<-\tau_*\},& |I_M|&\le C K_* .
 \end{aligned}                                                     \tag{E16}
\]
第一行在 \(T_0=1/d\) 处用切线。由 (E12) 第二行，\(B_1(T_0),B_1(2T_0)=h+O(L)\)，因为 \(B_M\) 在这两处均为本层紧形状。故 \(B_1'(T_0)\le C L/T_0\)。于是
\[
 B_1(\delta)-B_1(T_0)+(T_0-\delta)B_1'(T_0)\le C L .
\]
每项非负，在 \(I_1\) 上与 (E9) 同样至少 \(e^{-1}(1-\tfrac32e^{-1/2})\)。

第二行先处理 \([-M^{-3},-d)\)。由 \(B_1(1), B_1(T_0)\) 的上端和凸性，\(B_1(M^3)\le h+C L\)，故 (E12) 第一行给 \(B_M(M^3)\le h+C L\)。在 \(T_0,2T_0\) 两处 \(B_M=h+O(L)\)，以 \(M^3\) 代替上一段的 \(\delta\)，同一切线余量给此段至多 \(C L\) 个编号。这里 \(M^3/T_0\to0\)。

当 \(\tau_*=d\) 时第二行已证。否则取 \(T=T_0+1/\tau_*\)。从空间 \((M,M,M)\) 开始按 (E4) 的证法，
\[
                   B_M(T)\ge h-C L .
\]
若 \(T\le M^4\) 直接用本层紧形状，否则执行加倍，\(\log T=O(L)\) 由 (E3) 得到，\(T p_M=O(1)\) 由 (E11)、(E15) 及 \(\tau_*\) 的定义得到。每个 \(\mu_i\in[-d,-\tau_*)\) 的编号给 \(B_M(T_0)-B_M(T)\) 至少 \(e^{-1}(1-e^{-1})\)。全部正原指数的负贡献绝对值至多
\[
 C h\,p_M/\tau_*\le C h b/(M^2\tau_*) = C K_* .
\]
两段合并即得 (E16)。

## 7　把起点的高能尾上端送到末点

写 \(z_i=e^{\delta\lambda_i},\ y_i=e^{\delta\mu_i}\)，令
\[
 \alpha=e^{\delta b},\quad B=e^{3\delta b/4},\quad
 a=e^{-\delta\tau_*},\quad y_*=e^{-\delta/M^3},\quad
 N=\lceil M^3/\delta\rceil .
\]
由 (E11) 有 \(y_i\le B<\alpha\)。令
\[
 V(z)=\prod_{i\in I_1}\left(\frac{z-z_i}{\alpha-z_i}\right)^2,
 \quad
 Q_*(z)=
 \left(\frac{\mathsf T_k((2z-a-B)/(B-a))}
              {\mathsf T_k((2\alpha-a-B)/(B-a))}\right)^2
 \prod_{i\in I_M}\left(\frac{z-y_i}{\alpha-y_i}\right)^2,
 \qquad k=\lceil C_1 K_*\rceil .
\]
高能根可能出现在两张不同的表上，\(V\) 只消第一张，\(Q_*\) 的乘积只消第二张。二者在实轴非负、在 \(\alpha\) 等于一。由 §4 的系数估计，
\[
 \deg V=O(L),\quad\log\|V\|_1\le C L^2,\qquad
 \deg Q_*=O(K_*),\quad\log\|Q_*\|_1\le C_2 K_* L.
\]
确实 \(\log(1/(\delta\tau_*))=O(L)\)。在 \(z\in[a,B]\) 上全部乘积因子的模至多 1，且切比雪夫分母的反双曲余弦参数至少 \(c(M^2 L/h)^{1/3}\)。由 (E12) 第一行和 \(b=o(d)\)，
\[
 \sum y_i^N=B_M(\delta N)\le B_1(\delta N)+1\le C(h+C).
\]
取 \(C_1\) 充分大，则
\[
     \sum_{y_i\ge a}(y_i/\alpha)^N V(y_i)Q_*(y_i)\le1/4.        \tag{E17}
\]
在 \([y_*,a)\) 上实际的 \(y_i\) 已由 \(I_M\) 消掉。

剩余的 \(y_i<y_*\) 用第二个非负多项式处理。令
\[
   D=\lceil C_3 K_*\rceil,\qquad
   U(z)=z^N V(z)\left(\frac{\alpha-z}{\alpha-y_*}\right)^{2D}.
\]
固定 \(C_3\) 充分大，依赖 \(C_2\)。由 (E15)，
\[
 \log\|U\|_1=O(L^2+D L)=o(M^5),\qquad
          \delta[\deg U-N]=o(M^3).
\]
这里 \(N\asymp M^5\)，而 \(\delta\asymp M^{-2}\)。因此所有非零幂的真实时间均落在 (E12) 第一个区间，得到
\[
            \sum_i U(y_i)\le\sum_i U(z_i)+e^{-c M^5/2}.         \tag{E18}
\]
起点的 \(z_i\ge e^{-\delta d}\) 上有 \(V(z_i)\le1\)，且
\[
    0\le\frac{\alpha-z_i}{\alpha-y_*}
          \le\frac{\alpha-e^{-\delta d}}{\alpha-e^{-\delta/M^3}}
          \le C_\epsilon/M .
\]
末步用 \(b=o(d)\)。故其总贡献至多 \(C(h+C)(C_\epsilon/M)^{2D}\)。中段由 \(I_1\) 消掉。低于 \(e^{-1}\) 的 \(z_i\) 贡献至多
\[
     \exp\{o(M^5)+1-N\}\,B_1(\delta)\le e^{-c_1 M^5}.
\]
对 \(y_i<y_*\)，\(U(y_i)\ge y_i^N V(y_i)\)。由 (E18)、\(\log M\asymp L\) 及 \(K_* L=o(M^5)\)，取 \(C_3\) 充分大就有
\[
 \sum_{y_i<y_*} (y_i/\alpha)^N V(y_i)Q_*(y_i)
 \le e^{C_2 K_* L}\sum_i U(y_i)\le1/4 .
\]
结合 (E17)，主多项式 \(P_*(z)=(z/\alpha)^N V(z)Q_*(z)\) 使两张表的和相差至少 \(1/2\)，因为 \(P_*(\alpha)=1\)。但它的系数绝对和同样是 \(\exp(o(M^5))\)，且全部非零幂的时间仍在 \([M^3,2M^3]\)，和 (E12) 矛盾。这证明 (E1+)。两次使用 (E12) 都只比较正实时间的完整普通迹。

## 8　反向检查和复算

在单独一份谱上，取 \(h=N^3,\ b=N^{-3}\)，\(N^3-N\) 个原指数为 \(b/2\)，另 \(N\) 个为 \(-1/(2N)\)。时间一处原迹为 \(h+O(1)\)，原一阶导数为 \(O(1)\)，且由于指数和为 \(-1/(2N^2)\)，在 \(1\le T\le N\) 上有 \(F(T)\ge h-1\)。但在 \(\tau=1/(3N)\) 处有 \(N\) 个编号低于 \(-\tau\)。这说明 (E5) 中只用长时间下端和紧时间上端时，不能把 \(hb/\tau\) 直接删去。这个对照不实现同一真实表的双向换轴。

从项目根运行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-14/physical-excite106/check.py
~~~

脚本只用标准库，不写文件。它以有理数检查伸缩倍率、计数反向例、区间多项式和次数配平。两层极限、真实标记的传递和原相接口依上述纸面输入。
