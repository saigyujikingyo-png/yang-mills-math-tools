# 两条线相隔两格时，平均 TV 的两个误差项都能出现

沿 [同批面力联合平滑](Smooth.md) 的原场、记号和 (S3)。取连续 \(q\) 层，四周期至少 \(4q\)。两条预留直线分别在 \(x\) 和 \(y=x+2e_1\)。根在 \(x\)，\(A_t\) 是片上 \(x\to y\) 的两条正空间边之积。用原时间键 \(U_{t,x},U_{t,y}\) 取
\[
              R_t=U_{t,x},\qquad R'_t=A_t U_{t,y} A_{t+1}^{-1}.
\]
所选点表按主体要求预置，避开这两条线及其相邻点。这里用 \(A_t\) 表示短接头，不再表示主体 (S6) 中的前缀旋转。若 \(\beta\to\infty,\ q/\beta\to\infty,\ 0<\tau_0\le q/(6\beta m)\le T\)，则
\[
 \boxed{\quad
 E\,{\rm TV}(\mathcal L(Z,Z'\mid\mathcal O),K_\tau)
       \asymp_{\tau_0,T}\beta^{-1}+\sqrt{\beta/q}.
 \quad}                                                         \tag{R1}
\]
上端已由 (S2) 得到。下端中 \(\beta^{-1}\) 不需要这项特殊几何。下文从真实纵线和宽两格矩形给另一项。

## 1　边缘读数的下端

沿 (S24)，单键角密度在 \([(1+6\beta)^{-1/2},2(1+6\beta)^{-1/2}]\) 有绝对正的质量下端，由 \(\sin^2\theta\) 和 \(1-\cos\theta\) 在小角的二次比较直接积分。这给 \(1-a(6\beta)\ge c/\beta\)。对 (S24) 取对数，有
\[
 \log E[\Re Z\mid\mathcal O]
       \ge-3\tau/2+c\tau/\beta-C\tau d.
\]
由 \(m\to\infty\) 及 \(d=(6\beta m)^{-1}\)，末项为 \(o(\tau/\beta)\)。热核相应均值为 \(e^{-3\tau/2}\)。以 \(\Re Z\) 作有界测试，得到任一记录上的 \(c_{\tau_0,T}/\beta\) 下端。

## 2　两条原线的伴随前缀和

令 \(G_t=\operatorname{Ad}(V'_tV_t^{-1})\) 如 (S14)，索引 \(1\le t\le q\)，\(V_1=V'_1=1\)。写 \(\|\cdot\|_F\) 表 Frobenius 范。对 \(s<t\)，迹的循环性和空间接头相消给
\[
      \operatorname{tr}(G_s^\top G_t)=\chi_2(W_{s,t}),             \tag{R2}
\]
其中 \(W_{s,t}\) 是从 \(x\) 沿短边走到 \(y\)，沿时间直线走到第 \(t\) 片，沿反短边回 \(x\) 再退回的 \(2\times(t-s)\) 矩形。伴随字符 \(\chi_2(u)=4(\Re u)^2-1\)。

此矩形的伴随字符在普通 Wilson 圆下均值非负。为明确所用相和投影，给出直接证明。记 \(X,Y\) 为整片空间键，\(w\) 为正的片内权平方根，
\[
       T(X,Y)=w(X)w(Y)e^{-\beta|X-Y|^2/2}.
\]
这是正半定核，由实高斯特征或展开 \(e^{\beta X\cdot Y}\) 可知。它与逐点规变换对易。对片上点规群的一酉表示 \(D\)，定义
\[
 K_D(X,Y)=\int T(X,u\cdot Y)\,D(u)\,du .
\]
在向量值 \(L^2\) 上，\(K_D\) 是 \(T\otimes I\) 与正交投影 \(f(X)\mapsto\int D(u)f(u^{-1}\cdot X)\,du\) 的乘积，二者对易，故 \(K_D\ge0\)。平凡表示记 \(K_0\)。取实矩阵表示 \(D(u)M=\operatorname{Ad}(u_y)M\operatorname{Ad}(u_x)^\top\)，令 \(B\) 将标量函数乘以该片的 \(\operatorname{Ad}(A^{-1})\)。设时间圆有 \(L\) 层、\(l=t-s\)。沿实时间键的 Haar 积分给
\[
 E\chi_2(W_{s,t})
 =\frac{\operatorname{Tr}(B^* K_D^l B K_0^{L-l})}
        {\operatorname{Tr}(K_0^L)}\ \ge0 .                         \tag{R3}
\]
分子收缩矩阵指标时正好给 (R2) 的未归一化字符。各核对紧空间连续，幂积有迹，非负性由两只正算子的迹配对得到。

当 \(1\le t-s\le c_0\beta\)，由 [#288 L2](../physical-tube288/Local.md) 在 \(b=\max(2,t-s)\) 的界，
\[
 E\chi_2(W_{s,t})\ge 3-4E|1-W_{s,t}|^2
             \ge 3-C\max(2,t-s)/\beta \ge 1
\]
于充分小的固定 \(c_0>0\) 和充分大 \(\beta\)。若只用 L2 的增长边长版本，固定有界边长另由 L1 逐面相加即可。故 \(q/\beta\to\infty\) 时
\[
                  E\left\|\sum_{t=1}^q G_t\right\|_F^2\ge c q\beta. \tag{R4}
\]
长矩形只用 (R3)，没有把短时间近似延长。

## 3　保留真实前缀的一次鞅分解

本节给 \(\mathcal B\)，可用任意主体允许的预留线几何。记 \(\mathcal F_t\) 为再给第 \(t\) 步以前两线键后的信息，\(P_t=\operatorname{Ad}V_t,\ P'_t=\operatorname{Ad}V'_t\)。对 \(\mathcal B\) 已知的实数 \(c_t\)，\(|c_t|\le b\)，定义
\[
 H_t=\sum_{s=t}^q E[c_sG_s\mid\mathcal F_t]
      =P'_t L_t P_t^\top,\qquad H_{q+1}=0,\qquad
 \xi_t=H_{t+1}-E[H_{t+1}\mid\mathcal F_t].
\]
中间的 \(L_t\) 由 \(\mathcal B\) 已知，因为尚未用的线段独立。由 (S15) 前的几何衰减有 \(\|H_t\|_F\le C b\beta\)。逐项精确有
\[
             c_tG_t=H_t-H_{t+1}+\xi_t .                           \tag{R5}
\]
\(\xi_t\) 给 \(\mathcal F_t\) 均值为零。尤为有用的是
\[
 v_t=E[\|\xi_t\|_F^2\mid\mathcal F_t]\quad
 \text{只依赖 }\mathcal B,\qquad
 \sum_t v_t\le C b^2\beta q .                                    \tag{R6}
\]
确实两只前缀仅在 \(\xi_t\) 的最左最右正交相乘，剩下的是 \(\operatorname{Ad}(R'_t)L_{t+1}\operatorname{Ad}(R_t)^\top\) 减去其均值。因此 \(v_t\) 由该步的两只单键律确定。再用鞅正交，\(\sum v_t\) 是 \(\sum c_t G_t\) 给 \(\mathcal B\) 的方差。照 (S15) 展开，甚至有
\[
          E[\|\textstyle\sum c_tG_t\|_F^2\mid\mathcal B]
                      \le C\beta\sum c_t^2 .                    \tag{R7}
\]
在每个非对角项用 \(2|c_sc_t|\le c_s^2+c_t^2\) 即可。

取 \(c_t=1\)。设 \(M_t=\sum_{i<t}\xi_i\)。展开 \(\|M_t+\xi_t\|_F^4\)，条件均值中的一次项为零，三次项用 \(2\|M_t\|_F\|\xi_t\|_F^3\le\|M_t\|_F^2\|\xi_t\|_F^2+\|\xi_t\|_F^4\)。由 \(\|\xi_t\|_F\le C\beta\)，四次矩的增量至多 \(C v_t(E[\|M_t\|_F^2\mid\mathcal B]+\beta^2)\)。平方均值是 \(\sum_{i<t}v_i\)。当 \(q\ge\beta\) 时，(R5)–(R6) 给
\[
 E\left[\left\|\sum_t G_t\right\|_F^4\ \middle|\ \mathcal B\right]
       \le C(\beta q)^2 .
\]
结合 (R4) 并在一、二、四次矩间作 Hölder 插值，得到
\[
                 E\left\|\sum_t G_t\right\|_F\ge c\sqrt{\beta q}.  \tag{R8}
\]

## 4　有序端点的线性项

把四元数左乘写为四维实矩阵，\(J_i\) 是左乘纯虚基 \(e_i\)。定义线性映射
\[
       \mathcal L(G)=\sum_{i,j=1}^3 G_{ji}J_i\otimes J_j.
\]
给 \(\mathcal O\) 时，第 \(t\) 层的两只共轭增量的左乘张量积均值精确为
\[
 (1-u_t)I+\tfrac13 u_t\mathcal L(G_t),\qquad
 u_t=E[\sin^2\theta_t\mid\mathcal B],\quad
 c_t=\frac{u_t}{3(1-u_t)}=d(1-\delta_t)+O(d^2).                  \tag{R9}
\]
这里 \(0\le u_t\le\min(1/2,3d)\) 且 \(0\le c_t\le2d\)，由 (S4) 得最后的展开。置
\[
        Q_t=\prod_{s<t}^{\rm ord}(I+c_s\mathcal L(G_s)).
\]
由 (R9) 有 \(\|Q_t\|\le e^{C T}\)，\(\|Q_{t+1}-Q_t\|\le C_Td\)。用 \(\|\cdot\|_{2|\mathcal B}\) 表示给 \(\mathcal B\) 的均方根 Frobenius 范。先将 \(Q_t-I=\sum_{s<t} Q_s\mathcal L(c_sG_s)\) 分部求和，利用 (R7) 控制各部分和，得
\[
                \sup_t\|Q_t-I\|_{2|\mathcal B}
                      \le C_T d\sqrt{\beta q}.
\]
进一步有
\[
       \left\|Q_{q+1}-I-\sum_t\mathcal L(c_tG_t)\right\|_{2|\mathcal B}
                              \le C_T d^2\beta q.                 \tag{R10}
\]
确实对差 \(\sum_t(Q_t-I)\mathcal L(c_t G_t)\) 代入 (R5)。含 \(H_t-H_{t+1}\) 的和用 \(Q_1-I=0,\ H_{q+1}=0\) 分部求和，费用至多 \(C_T qd\sup_t\|H_t\|_F\le C_Td^2\beta q\)。含 \(\xi_t\) 的和是鞅差之和，因为 \(Q_t\) 对 \(\mathcal F_t\) 可测。平方均值至多
\[
        C\sum_t v_t\|Q_t-I\|_{2|\mathcal B}^2
                    \le C_T(d^2\beta q)^2 .
\]
这里用了 (R6) 的条件方差只依赖 \(\mathcal B\)，无须对乘积作独立近似。

令 \(D_{\mathcal O}=E[\Im Z\otimes\Im Z'\mid\mathcal O]\) 为 \(3\times3\) 实矩阵。将 (R9) 的有序积作用于 \(1\otimes1\)，再投影到虚部张量积。由于 \(\mathcal L(G)(1\otimes1)\) 的该投影就是 \(G^\top\)，(R10) 给
\[
 D_{\mathcal O}
   =\left(\prod_t(1-u_t)\right)
           \left(d\sum_tG_t^\top+E_{\mathcal O}\right),\qquad
 E\|E_{\mathcal O}\|_F\le C_T\left(
        d^2\beta q + d\sqrt{\beta q}\,(\beta^{-1}+d)\right).       \tag{R11}
\]
从 \(c_t\) 换到 \(d\) 用 (R7) 和 \(E\delta_t^2\le C/\beta^2\)。外部乘积在 \([e^{-6T},1]\)。因为 \(d\sqrt{\beta q}=\tau\sqrt{\beta/q}\to0\)，(R8) 与 (R11) 合起来给
\[
                   E\|D_{\mathcal O}\|_F
                        \ge c_{\tau_0,T}\sqrt{\beta/q}.
\]
独立热核的该矩阵均值为零，且 \(\|\Im Z\otimes\Im Z'\|_F\le1\)。以给定记录的矩阵方向作标量内积，条件 TV 至少是 \(\|D_{\mathcal O}\|_F/2\)。这证明 (R1)。该下端使用保留整份记录后的范数，不能把期望移进范数后沿用。

## 5　比例条件的反查

在本页同一几何取 \(m=1\)，固定充分小的 \(\tau>0\)，令 \(q/(6\beta)\to\tau\)。此时 \(q/\beta\) 有界。直接在 (R9) 中展开全乘积到一次，二次以上的算子范和至多 \(C(qd)^2\) 于 \(qd\le1\)，得
\[
 E[\Im Z\cdot\Im Z']
   = d\sum_t E[(1-\delta_t)\operatorname{tr}G_t]
            +O(qd^2+(qd)^2).
\]
利用 \(G_1=I\)、(R2) 及 #288 L2，每个 \(E\operatorname{tr}G_t\ge3-C\max(2,q)/\beta\)，而 \(E\delta_t\le C/\beta\)。故左端的下极限至少 \(3\tau-C'\tau^2>0\)。这里连不保留记录的联合读数也与独立热核分开。主体未声称所有有限比例或所有几何都有这一现象。
