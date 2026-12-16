# 一种只在原方体上取期望的正隙判据

本页使用 (V1)、(V5) 和 [单轴递推](RECURSION.md)。在 (V1) 的固定层版本用 \(x_j=b_j\)。所有观测均在时间长 \(R\) 的原立方 Wilson 律 \(P_R\) 上；短圆只在证明中出现。保留 \(s\in\mathbb N,\ s\ge1,\ t=128s,\ R\ge2t\)。固定 \(m\ge m_0\)，\(N\ge m\)。令
\[
 k=\lfloor R/(4s)\rfloor,\qquad
 I_i=[2(i-1)s,2is],\qquad i=1,\dots,k .
\]
取 \(Y_i\) 为 \(I_i\) 两张完整原端片，\(B_i\) 为该弧中心时间 \((2i-1)s\) 的第 \(m\) 层 [B6](RECURSION.md) 粗带。选 \(m_0\) 足够大，所有读锥都在弧内，弧中心为各层格点。写三者的实际联合密度比
\[
   f_i=\log\frac{dP_R(B_i\mid Y_i)}{dP_R(B_i)},\qquad
   W_{R,N,m}(s)=\frac1{k R^3}\log E_{P_R}
                           \exp\!\left(\sum_{i=1}^k f_i\right).      \tag{C1}
\]
每个位置的粗带都用同一步骤的真实条件抽样，弧内时间边全保留。用条件概率公式是为了精确说明被积函数。给定 \(Y_i\)，分子只需该弧的原 Wilson 桥及原核；分母是原方体的一条带边缘。有限格上各处严格正。若 \(m<N\)，带内各边给定上一层和标签后独立加噪，两边的条件密度上下端均为 \(e^{\pm C b_{m+1}\#B_i}\)，故对任意固定 \(m\) 有 \(0\le W_{R,N,m}(s)\le C_m\)，下端由 Jensen。这里没有把 \(k\) 个读数当作独立。

**比较。** 在上述范围，一致有
\[
        \frac{J_R(128s)}{R^3}\ \le\ \frac{H_{128s}}{R^3}
            \ \le\ 3 W_{R,N,m}(s)+C\left(e^{-c b_m^2}+\frac{s}{R}\right).
                                                                    \tag{C2}
\]
特别可取 \(m=m(s)\) 为满足 \(m\ge m_0,\ b_m\ge K\sqrt{s}\) 的首层，\(K\) 为预定常数。此时 \(d_m\le e^{C_K(1+\sqrt{s})}\)。令 \(W_*(s)\) 为沿原提取 \(\liminf_R\liminf_N W_{R,N,m(s)}(s)\)。由 [CONE (7)](../physical-cone83/CONE.md)
\[
       \Delta_\xi\ge
           \frac1{128}\min\left\{c K^2,\
              \limsup_{s\in\mathbb N,\ s\to\infty}
                       \frac{-\log W_*(s)}{s}\right\}.            \tag{C3}
\]
右侧若非正只给平凡界。数字 128 是为留出吸收余量选择的。这个判据检测长方体原律上的**重复信息密度的指数矩**，并非第 83 轮已经上控的平均互信息。这里尚未证明 (C3) 的指数为正。

## 1　跨缝的相对熵只付一笔

令 \(R'=4ks,\ p=2k,\ q=64,\ \ell=2s\)。在相同的空间 \(R^3\) 和裸参数下，用 [B1](BRIDGE.md) 把 \(P_t\) 的弧延拓到圆长 \(R'\)，得律 \(\sigma\)，\(D(\sigma\Vert P_{R'})\le(p/q)H_t\)。再只保留 \(I=[0,R/2]\) 的原始场，含端片。这一段包含所有 \(I_i\)。设 \(r=dP_{R',I}/dP_{R,I}\)。切开端片并积分外弧，端点 \(x,y\) 给
\[
   r=e^{S(R)-S(R')}K_{R'-R/2}(x,y)/K_{R/2}(x,y),\qquad
   \log E_{P_{R,I}} r^2=F(R)+F(2R'-R)-2F(R')=:G .
\]
这里 \(K\) 取同一原转移的真空归一核。端片密度是 \(K_{R/2}^2 e^{-S(R)}\)，所以直接消去分母。因 \(R-R'<4s\)，有
\(G\le S(2R'-R)\le C R^3\)，末项使用已证 (V5)。没有再花一份未知的 \(H_t\)。相对熵变分给
\[
 D(\sigma_I\Vert P_{R,I})
 \le 2D(\sigma_I\Vert P_{R',I})+\log E_{P_{R',I}}r
 \le (2p/q) H_t+C R^3 .                                           \tag{C4}
\]
第一步用 \(E_{\sigma_I}\log r\le D(\sigma_I\Vert P_{R',I})+\log E_{P_{R',I}}r\)。因此 \(2s\) 不需要整除原物理 \(R\)。

## 2　原桥中的条件律

按共同原核给 (C4) 两侧添加带内读数，散度不增。每条 \(I_i\) 在 \(\sigma\) 中具有真实 \(P_t\) 边缘。给定 \(Y_i\) 后弧内原始场与所有内部标签的条件律在 \(P_t,P_R\) 上相同，因原场有完整端片 Markov 分割。故
\[
 E_{\sigma} f_i=I_{P_t}(B_i:Y_i)+D(P_t(B_i)\Vert P_R(B_i)).
\]
在 \(P_t\) 上与中心相距 \(t/4\) 的原片 \(X\) 在弧外。因而 \(I_{P_t}(B_i:X)\le I_{P_t}(B_i:Y_i)\)。对 \(\sum_i f_i\) 用熵变分及 (C4)，除以 \(k\)，各位置平移等价，得到
\[
      I_{P_t}(B_m(0):X)\le R^3 W_{R,N,m}(s)
                                +(4/q)H_t+C R^3 s/R.             \tag{C5}
\]

## 3　只释放未观测的细层

在 [B9–B10](RECURSION.md) 使用 [AREA §4](AREA.md) 给的 \(D_j\)。增大固定 \(m_0\) 后，所有 \(m\ge m_0\)、\(t\ge1\) 有
\[
         \sum_{j>m}\eta_j\le H_t/16+C R^3 e^{-c b_m^2}.
\]
第一项由 (B11) 的可和性，第二项因为 \(b_{j+1}-b_j\ge c_G\log 3\)。代入 \(H_t\le 2I_{P_t}(B_N(0):X)\) 与 (C5)，未知熵在右边的系数至多 \(8/q+1/8=1/4\)。移至左侧便得 (C2)。

## 4　单弧算子和任意参考带律

还可把所需上端写成切开一条弧时的一个范数。令 \(m<N\)，用原带的乘积概率 Haar 为 \(db\)。取任意概率密度 \(w(b)\)，在当前有限格上它和倒数有界，界可依赖全部参数。给定原端片 \(x,y\) 后真实的弧读数密度记为 \(a_s(b\mid x,y)\)。定义
\[
 \begin{split}
   L_w(x,y)&=\int \frac{a_s(b\mid x,y)^2}{w(b)}\,db
       =1+\chi^2(a_s(\cdot\mid x,y)\Vert w),\\
   A_w(x,y)&=K_{2s}(x,y)L_w(x,y),\\
   U_{R,N,m}(s)&=R^{-3}\inf_w\log\|A_w\|_{L^2\to L^2}.
 \end{split}                                                       \tag{C6}
\]
端片均用原概率 Haar。这里 \(A_w\) 只是非负核，不需正半定，也不要求 \(w\) 具有时间反射对称性。有限格上的核有界。用 \(K_{2s}\) 的非负真空本征函数作两边检验，\(\|A_w\|\ge1\)。用原方体的带边缘作为 \(w\)，得 \(0\le U_{R,N,m}(s)\le C_m\)。

在 (C1) 将分母替换成 \(w\)，记所得量为 \(W_w\)。在 (C5) 之前的计算中，非负余项只改为 \(D(P_t(B_i)\Vert w)\)。因此 (C2) 对每个 \(W_w\) 仍成立。按各段端片条件独立性，相邻弧虽然共用端片，给定所有端片后内部威尔逊桥及带内抽样分离。直接积分得
\[
 \begin{split}
 e^{k R^3 W_w}
   &= e^{-S(R)}\operatorname{Tr}\big(A_w^k K_{R-2ks}\big)\\
   &\le \|A_w\|^k e^{S(R-2ks)-S(R)} .
 \end{split}                                                       \tag{C7}
\]
因 \(R-2ks\ge R/2\)，由 (V5)，附加误差除以 \(kR^3\) 后至多 \(Cs/R\)。所以
\[
 \boxed{\quad
 \frac{H_{128s}}{R^3}
       \le 3U_{R,N,m}(s)+C\left(e^{-c b_m^2}+\frac{s}{R}\right).
       \quad}                                                     \tag{C8}
\]
(C3) 的 \(W_*\) 可换成 \(U_*=\liminf_R\liminf_N U_{R,N,m(s)}\)。此处 \(m<N\) 自动可取。不需要对全部端片作最坏情形估计。

一个更具体的充分条件可用 Schur 检验。若对某一 \(w\) 和几乎处处有限严格正的端片权 \(h_1,h_2\) 有
\[
 \int A_w(x,y)h_2(y)\,dy\le e^{R^3\delta} h_1(x),\qquad
 \int A_w(x,y)h_1(x)\,dx\le e^{R^3\delta} h_2(y),
\]
则 Cauchy 不等式给 \(U_{R,N,m}(s)\le\delta\)。两权都取 \(K_{2s}\) 的真空函数时，就是用原真空 Markov 转移平均 (C6) 的条件二阶矩，再取首端或末端的上端。这里尚缺当 \(m=m(s)\) 增长时每空间体积的对数能达到 \(e^{-c s}\) 的估计。


## 5　允许任意固定的正分数阶

对 \(0<\alpha\le1\) 固定，令 \(q_\alpha=2\lceil32/\alpha\rceil,\ t=2q_\alpha s,\ R\ge2t\)。将 (C6) 的 \(L_w\) 换为
\[
       L_{w,\alpha}(x,y)=\int a_s(b\mid x,y)^{1+\alpha}
                                                   w(b)^{-\alpha}\,db,
       \qquad U_\alpha=R^{-3}\inf_w\log\|K_{2s}(\cdot,\cdot)
                                                  L_{w,\alpha}(\cdot,\cdot)\| .
\]
范数仍指把两核逐点相乘后所得算子的 \(L^2\) 范数。用 \(\alpha f_i\) 做熵检验，(C5) 中热熵系数改为 \(4/(\alpha q_\alpha)\le1/16\)，(C7) 则精确给上述核。于是
\[
     H_{2q_\alpha s}/R^3
      \le (3/\alpha)U_\alpha+
               C\left(e^{-c b_m^2}+ s/(\alpha R)\right).
\]
因而只需任一固定 \(1+\alpha>1\) 阶的桥密度矩达到所需衰减，(C3) 中的 128 相应换成 \(2q_\alpha\)。不能在此直接令 \(\alpha\downarrow0\)，因为热时距随之变长而指数下端也同时变小。

