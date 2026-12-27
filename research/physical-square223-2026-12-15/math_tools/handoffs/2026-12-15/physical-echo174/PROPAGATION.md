# 用同一物理谱的方差控制辅助换号

2026-12-17，EC16–25。只用[原格 EC1–9](SETUP.md)和[外权 EC10–15](BRIDGE.md)。这里可以把未报某号的各类读数一起算，故不要求杂票独立、对手也不要求是好号。

## 1　一个原号的物理方差

固定 \(0<\eta<1,\ D\ge1\)。事先选整数
\[
 r\ge 4(D+2)/\eta,\qquad Q\ge(D+2)/\eta,\qquad N\ge Q+1,\qquad
       4\mid m,\quad m\ge8(Q+r+1).
 \tag{EC16}
\]
短胞、连续胞和最外壁用 EC5–8。在 \(J_*\) 中有 \(P_j\ne0\) 时置
\[
 \alpha_j=\langle f_j,W_{1/2} f_j\rangle,\qquad
 v_j=\|W_{1/2} f_j-\alpha_j f_j\|^2
     =\langle f_j,W_1 f_j\rangle-\alpha_j^2 .
 \tag{EC17}
\]
若 \(P_j=0\) 令 \(v_j=0\)。\(W_{1/2}\) 是半周的真实整步。由 EC2、EC9，
\[
 \sum_{j:P_j\ne0}\big[v_j+(\alpha_j-1)^2\big]\le C .
\]
求和始终限于 \(J_*\)。再删去 \(|\alpha_j-1|>X^{-\eta/2}\) 的至多 \(CX^\eta\) 个号，保留集合 \(J_0\)。对 \(J_0\) 中有主根的号以及下文各正长 \(t\)，
\[
 \|(W_t-\alpha_j^{2t})f_j\|^2\le C v_j,\qquad
       |\alpha_j^{2s}-\nu_j^{2N}|\le C X^{-\eta/2}.
 \tag{EC18}
\]
第一式用谱定理。在 \(0\le x\le C,\ 1/2\le y\le2\) 上，
\(|x^{2t}-y^{2t}|\le C'|x-y|\)，
因为 \(x\le1/4\) 时分母有正下界，其余用导数界。零根也可处理。第二式用 EC8 后的主根界。没有假定全部号共用一个平均能量。

令
\[
                D_j=W_s-H_j^{2N}.
\]
这是宽 \(s\) 的一组连续胞上事件 \(B_h\ne j\) 的真插入核。它逐点非负且算子范数有界，未用算子半正性。由 EC18，
\[
 D_j f_j=(\alpha_j^{2s}-\nu_j^{2N}) f_j+e_{sj},\qquad
 W_t f_j=\alpha_j^{2t} f_j+e_{tj},\qquad \|e_{\cdot j}\|\le C\sqrt{v_j}.
 \tag{EC19}
\]
这里两处误差都来自同一物理传递。对 \(Q\) 个 \(D_j\) 和有界个空隙核的任意有序乘积 \(R\)，
\[
 \|R f_j\|\le C\big(X^{-Q\eta/2}+\sqrt{v_j}\big).
 \tag{EC20}
\]
沿相乘方向取第一次用到 \(e\) 的位置，之前均为标量，之后只用有界算子范数。全取标量的一项有 \(Q\) 个小因子。误差项只相加，没有把 \(v_j\) 连乘，也没有重复利用 EC11 的后验收益。

## 2　两侧在原圆上合拢

EC15 末行的剩余事件，在 \(h\) 左右各 \(Q+r\) 个近邻组中都能找出 \(Q\) 个不报 \(j\) 的组。按这两份有限子集取并。它们分别严格位于 \(t_h\) 向左和向右的四分之一周内，预留的空隙都是固定正宽。令 \(R_-,R_+\) 为从源组两边界向外到 \(t_h\pm L/4\) 的两段，含选中的 \(D_j\) 及真空隙，核的首变量在源组。左半段按反向读，因为胞号和传递对称，转置后仍由原来那些因子相乘。余段长恰为 \(1/2\)。原事件的质量满足
\[
 \begin{aligned}
 X_c\Pr\{B_h=j,\ B_l\ne j\ \text{于选定的两组位置}\}
 &=\operatorname{Tr}(R_-^* H_j^{2N} R_+ W_{1/2})\\
 &\le C\big(\|R_-^*H_j^N\|_{\mathrm{HS}}^2+
                 \|R_+^*H_j^N\|_{\mathrm{HS}}^2\big)\\
 &\le C\big(v_j+X^{-D-2}\big).
 \end{aligned}
 \tag{EC21}
\]
最后一步把 \(H_j^N\) 按 EC9 分开，主项用 EC20 的反序乘积，余项直接用 EC9。无主根时只剩余项。注意两侧的有向距离都由实际中心相减，未要求 \(m\mid L\)。

因此有逐列结论及任意子集结论
\[
 \boxed{\quad
 XL^2\ell\,\|{\cal D}F_j\|^2\le C(v_j+X^{-D-2})\quad(j\in J_0),\qquad
 \sum_{j\in J_0}\|F_j-I_j\|^2\le C/X .
 \quad}
 \tag{EC22}
\]
还可按原 \(d_j\) 保留逐号误差 \(C d_j+C X^{-D-3}\)。若只有短促的错报在 EC14 达到 \(1/X\) 总预算，而物理主向量几乎不转，EC22 把这一部分费用从梯度中去掉。

## 3　零动量的三次热迹

置
\[
 \begin{split}
 {\cal V}(J)&=\sum_{j\in J} v_j,\qquad J\subset J_0,\\
 {\cal T}_0(\sigma)&=Z_0(2\sigma+1)-
                {Z_0(2\sigma+1/2)^2\over Z_0(2\sigma)}\ge0 .
 \end{split}
\]
只要三次带空间平移平均的真实热迹，就有
\[
 \boxed{\quad
 {\cal V}(J)\le C {\cal T}_0(\sigma)\le C' .
 \quad}
 \tag{EC23}
\]
事实上 \(v_j=\min_a\|(W_{1/2}-a)f_j\|^2\)。先给所有号同一 \(a\)，用 EC9，再取最小，
\[
 {\cal V}(J)
 \le C \min_{a\in\mathbb R}\operatorname{Tr}
       P_0W_{2\sigma}(W_{1/2}-a)^2
 = C{\cal T}_0(\sigma).
\]
取 \(a=1\) 并用 EC2 得最后上界。不允许把归零以前的共同体积因子删在三项中的某一项。共同乘 \(e^{ct}\) 时，三迹余量整体乘 \(e^{c(2\sigma+1)}\)。换成 B1 许可的另一有界平移只改固定倍数。还可将 \(1/2\) 换为任一固定 \(0<t\le(2-2\sigma)/2\) 的实际步，EC18 按 \(x^{t'/t}\) 重做。三迹都须在这一工作空间上读。

若只有更长的热时起点 \(a>2\sigma\)，取 \(0<b'<2\sigma\) 及固定时间差 \(t\)，三项均落在 EC2，定义
\[
 T(u,t)=Z_0(u+2t)-Z_0(u+t)^2/Z_0(u).
\]
则
\[
 T(2\sigma,t)\le C\,T(a,t)^{(2\sigma-b')/(a-b')}.
 \tag{EC24}
\]
用 \(A=Z_0(a+t)/Z_0(a)=1+O(1/X)\) 固定共同中心。对
\(\sum_{\lambda,\,\mathbf m=0} e^{u\lambda}(e^{t\lambda}-A)^2\)
在 \(b',a\) 两端用 Hölder。前端由 EC2 有界，后端等于 \(T(a,t)\)，中间允许重取最优中心。实际整数 \(b'\) 近邻可固定成 \(b'=\sigma\)。常数和指数都依赖几何，不能将短时起点无损改成长时。

## 4　物理侧的必要条件

平稳辅助扩散从原场出发，写
\[
 p(v)=\sum_j\langle I_j,(1-e^{-vH_0})I_j\rangle,\qquad
 m_A=\min\{m\in{\mathbb N}:p(m)\ge1/4\}.
\]
每个 \(1-e^{-vH_0}\) 介于零和单位之间，并小于 \(vH_0\)。故任意 \(J\subset J_0\) 同时有
\[
 \begin{aligned}
 p(v)&\le p(J^c)+C/X+
       {Cv\over XL^2\ell}\,[{\cal V}(J)+X^{-D}],\\
 m_A&\ge {cXL^2\ell\over{\cal V}(J)+X^{-D}}
                  \qquad(p(J^c)\le1/8).
 \end{aligned}
 \tag{EC25}
\]
\(p(J^c)=\sum_{j\notin J}p_j\)。第一行对保留号用 EC22 和平方三角，对其他号直接用 \(p_j\)。第二行代首达时刻。相对未改进的下端，\({\cal V}(J)=O(1/\ell)\) 多一整幂 \(\ell\)，\({\cal V}(J)=O(1/X)\) 多一整幂 \(X\)。只用 EC23 的总三迹也是充分条件。

反过来若 \(m_A\le C_0 XL^2\ell\)，则满足该质量条件的每个 \(J\) 都须 \({\cal V}(J)\ge c(C_0)>0\)。由 EC23 先去掉 \(v_j>C_1/X\) 的号，使去掉质量小于 \(1/16\)。再看 \(v_j<c_1/X\) 的集合，若它的补集质量至多 \(1/8\)，会与刚得的下端矛盾。故至少 \(cX\) 个号同时满足
\[
                c_1/X\le v_j\le C_1/X .
\]
这是零空间动量下的逐号要求。即使有一条特征值偏离一的根，也还要看它与这些物理主向量如何重叠。现有 S1 只给上端，未给 \({\cal V}(J)=o(1)\)。
