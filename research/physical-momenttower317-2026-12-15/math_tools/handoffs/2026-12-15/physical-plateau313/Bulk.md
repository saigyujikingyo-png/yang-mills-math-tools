# 真峰删去整个平台后仍有三维全零质量

取 [Angle 的同一历史](Angle.md)、[A277.9](../physical-peakrelay277/README.md) 的任一充分晚真峰。先固定充分大的 \(m\)，允许常数依赖它，再在峰列上 \(T\to\infty\)。写 \(h=h_n,\ a=a_n\to1/m,\ \log h=aT+O_m(1)\)。共同减法后
\[
 Z(S,x)=\sum_i e^{x\mu_i(S)}=\sum_j e^{S\lambda_j(x)},\qquad
 a=\max_j\lambda_j(1),\qquad Z(T,1)=2h+O_m(T).
\]
保留原空间 \((T,1,1)\) 的三维整数 \(P\)。以下均在热时一计重。

**结论 B1。** 存在 \(c>0\)，使
\[
 \boxed{\quad
    \sum_{P_i(T)=0} e^{\mu_i(T)}\ \ge\ h(1+cT^{-5/2}),\qquad
    p_1(P=0)\ \ge\ \tfrac12+c' T^{-5/2}.
 \quad}                                                         \tag{B1}
\]
这里扣掉的 \(h\) 是实际热迹量。按 [E1](Exponential.md) 可以先任取 \(\lfloor h(1-e^{-\sigma T})\rfloor\) 份全零近平台根再删去。剩余下端仍成立，也允许删去热质量至多 \(h(1+o(T^{-5/2}))\) 的任意部分。若没有 [R1](Right.md)，剩余根仍可能在平台能窗内。

**结论 B2。** 加 R1 后，用 R2 的固定 \(0<d<D\) 有
\[
 \boxed{\quad
  p_1\{P=0,\ -DT\le\mu\le-dT\}\ge cT^{-5/2}.
 \quad}                                                         \tag{B2}
\]
从而同一深带至少有 \(ch e^{dT}T^{-5/2}\) 份三维全零根。某一宽一深箱的原权至少 \(cT^{-7/2}\)。不需要在长边和横轴中留旁观轴。B1 不需要下穿导数，B2 也只另用 R1。

## 一　两点的共同平台方向

取
\[
 H=C_m\log T,\quad S=T+H,\quad R=\sqrt T,\quad V=S+R,
 \qquad a H\ge 12\log T .
\]
只对这三个长度使用同一平凡角色行的实正算子 \(B(v)\)，见 [U3](Return.md)。\(N=\lceil T\rceil\)，简写 \(B_W=B(W/T-1)\)，\(W=T,S,V\)。取一个有限的平移分母 \(Q\)，使 \(T,S\) 两处 \(|\mu|\le1\) 中模 \(Q\) 的全零均为真全零。后面还会增大 \(Q\)。由 E3–E8，同时有两只子空间 \(E_T,E_S\)，满足
\[
 \begin{gathered}
 \dim E_T=\dim E_S=h(1+O(e^{-c_0 T})),\\
 E_W\subset{\bf1}_{\{|\mu(W)|\le e^{-c_0T}\}}(B_W)\mathscr H
 \quad(W=T,S),\qquad
 \|\Pi_T-\Pi_S\|\le C H/T                                      \tag{B3}
 \end{gathered}
\]
其中 \(\Pi_W\) 是到所选子空间的正交投影。它们可以只占所列谱窗的一部分。

为证明 B3，在 E8 末尾**同时**加两次 \(JF(z)Y_{\le K}(z)f=0\)，损失至多 \(2\operatorname{rank}J\)。对剩余的同一系数空间，各 \(Y_{\le K}(z)\) 最小奇异值至少一。E7 给在 \([1,3]\) 上一致有界的导数，两个取值的算子范数差至多 \(CH/T\)，因为 E3 的 \(d\) 已经固定。先取共同的残差率，再把它减半定义真实近零窗。由谱定理，所选图对相应窗外的投影范数指数小，故投到窗里秩不变，投后最小奇异值至少 \(1/2\)。对任一投后图上的单位向量，取相同系数的另一个图向量作距离比较，两次给出 B3。这个结论只比较同一解析表示中的子空间，未追踪任何单根的动量或本征向量。

## 二　稍晚的三维全零检验

相同长轴热时间上，以首指数作界，
\[
 e^{aW}\le Z(W,1)\le e^{a(W-T)} Z(T,1)\le C e^{aW},\qquad W\ge T. \tag{B4}
\]
N10 的三维角积分只用 N9 与 [I6](../physical-rootmarks308/Thermal.md)。在 \(S\) 处 \(\log(2+h)=O(S),\ A_n(1)=a\ge1/(2m)\)，两条件仍成立。故按 [N10 的证明](Angle.md) 于 \(S\) 作角积分，三维全零根的质量至少 \(c S^{-5/2} Z(S,1)\)。取足够大的固定 \(D_0\)，删去 \(\mu<-D_0T\) 只损失指数小的比例。确实 \(Z(S,1/2)\le e^{C_m T}\) 由 R4 和短边紧段首指数上端给出。正端同理由 \(Z(S,1)\) 控制。取一组正交单位本征向量 \(f_i\) 表示保留的全零根。模 \(Q\) 计算时可预先让 \(Q\) 在该段内也无混叠。

去掉 \(\|\Pi_S f_i\|^2>T^{-4}\) 的向量。以 \(B_S^N\) 取迹，这批的 \(S\) 权至多
\[
  T^4\operatorname{Tr}(\Pi_S B_S^N)\le 2T^4 h\le C T^{-8} Z(S,1).
\]
于是余下指标集 \(\mathcal I\) 满足
\[
 \sum_{\mathcal I} e^{\mu_i(S)}\ge c T^{-5/2} e^{aS},\qquad
 \|\Pi_T f_i\|\le C H/T,\qquad
 r_i=e^{\mu_i(S)/N}\in[c_1,C_1].                               \tag{B5}
\]
关键是先平移 \(C_m\log T\) 才应用 N10。若直接用在原峰上，已有平台足以支付全部 N10。

## 三　用第二个更晚的点校正传回费用

在 \(B_T\) 上把 B3 所用整个窄窗的本征值置为一，其余不动，得 \(\widetilde B_T\)。这是范数指数小的改动，对 \(N\) 次幂迹造成 \(O(h e^{-c_2T})\) 的误差，由窗内计数至多 \(2Z(T,1)\) 即得。置平后与 \(\Pi_T\) 对易。令
\[
        s_i=\langle f_i,(I-\Pi_T)\widetilde B_T(I-\Pi_T) f_i\rangle,
 \qquad v_i=\langle f_i,B_V f_i\rangle .
\]
\(s_i\) 与 \(\langle f_i,B_T f_i\rangle\) 的差至多 \(O((H/T)^2)\)。对 \(\log\langle f_i,B_W f_i\rangle\) 在 \(S\) 两侧作 Taylor，因 B5 及 U3，二阶导数一致为 \(O(T^{-2})\)。记 \(\theta=R/(R+H)\)，得
\[
 r_i^N\le
   \exp\{C(HR+H^2)/T\}\, (s_i^N)^\theta(v_i^N)^{1-\theta}.         \tag{B6}
\]
一阶项按 \(-\theta H+(1-\theta)R=0\) 精确消失。对 \(x\mapsto x^N\) 的 Jensen（零补齐缺少的长度）和正交性给
\[
 \sum_{\mathcal I}s_i^N\le\operatorname{Tr}[(I-\Pi_T)\widetilde B_T^N],
 \qquad \sum_{\mathcal I} v_i^N\le Z(V,1).
\]
合用 B5、B6、Hölder、B4，且 \(\theta T+(1-\theta)V=S\)，得到
\[
 e^{-aT}\operatorname{Tr}[(I-\Pi_T)\widetilde B_T^N]
 \ \ge\ 
   (c T^{-5/2})^{1+H/R}\exp[-O((HR+H^2)/T+H/R)]
 \ \ge\ c' T^{-5/2}.                                             \tag{B7}
\]
取等距第三点会把 \(5/2\) 变为 5。这里 \(H\log T/R=o(1)\)，故没有损失幂次。

最后加回 \(\Pi_T\) 的整块迹并撤销置平。所有常数与 \(Q\) 无关，沿整除链 \(Q\to\infty\) 用 \(Z(T,1)<\infty\) 支配，即证 B1。若有 R1，[R2](Right.md) 的浅带质量至多 \(h(1+O(e^{-\sigma T}))\)。以 B1 减去它，得 B2。

B1–B7 只用解析算子、正热权与同一组有限平移。它们未给最上根外的谱隙或 Wilson 原史输入。与三类对照及物理限序的关系见 [Angle 第六节](Angle.md)。
