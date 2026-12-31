# 把半侧壁放回端点，CA4 的平均亲和度由一只谱控制

沿 [P1–P2](Cross.md) 固定公共 \(c\)，记 \(X=(s,B), Y=(t,C)\) 和 \(K(a,X)=K_s(a,B)\)。以下也适用于两臂相同、外权 \(W(X,Y)\) 逐点严格正且自伴半正定的普通有限表。取 [CA4–6](Pairing.md) 的 \(h=1\)。写
\[
 n_x=\|K(\cdot,x)\|_2,\ u_x=K(\cdot,x)/n_x,\ G_{xy}=\langle u_x,u_y\rangle,\quad
 P_{xy}=p(X=x,Y=y\mid c)=H_{xy}G_{xy},\quad H_{xy}=W_{xy} n_xn_y/\mathcal N .
\]
\(H\) 在本页只表示重加权外部。用 \(m=P_X=P_Y\) 的真实边缘，令
\[
 T=\int |u_x\rangle\langle u_x|\,dm(x),\qquad
 N=\operatorname{Tr}\sqrt T,\qquad S(T)=-\operatorname{Tr}T\log T .
\]
\(\operatorname{Tr}T=1\)。删去零列。将 \(H\) 正对角双边缩放到边缘 \(m\) 得 \(Q\)，写 \(H_{xy}=\tau_x Q_{xy}\tau_y\)。则
\[
 \boxed{\quad E_P[-\log G_{XY}]+D(P\Vert Q)
 \le -2\int\log\langle u_x,\sqrt T u_x\rangle\,dm(x)
 \le S(T)\le 2\log N\le\log\operatorname{rank}T .\quad}             \tag{G1}
\]
因此对同一份原侧壁 \(Z=(c,s,t)\) 的联合信息，以下条件互信息均按当前固定的 \(c\) 平均，
\[
\begin{aligned}
 I(A:BC\mid Z)&+I(A:t\mid X,c)+E_mD(p(A\mid X,c)\Vert u_X^2)+D(P\Vert Q)\\
 &\le I(A:B\mid Z)+S(T).                                         \tag{G2}
\end{aligned}
\]
G2 也可将 \(S(T)\) 换成 G1 更紧的积分。与 [CA4](Pairing.md) 逐份侧壁联用另得
\[
 I(A:BC\mid Z)\le E_{s,t\mid c}\log(N_-^{s,t}N_+^{s,t})+S(T)-D(P\Vert Q).        \tag{G3}
\]
这里 \(N_\pm^{s,t}\) 仍为给两份**真实**侧壁后的单端加权迹范数。固定两臂相同、外部真半正定时可去掉 \(s,t\)，于是 G3 至多 \(4\log N\)。合并字母时 \(T\) 也携带半侧壁对中墙的影响，不可用给定一份 \(s\) 的 Gram 算子代替。单独将 \(I(A:BC\mid Z)\) 放大为 \(I(A:XY\mid c)\) 后可用全局 CA4 读到同一 \(4\log N\) 上端。

**证明。** 对有限表和每个固定有限 Wilson 格，正密度连续且有依格上下正界。可对 \(f\mapsto\log m-\log(H e^f)\) 在振幅范数模常数上迭代。导数所用各行概率密度有共同下部 \((\min H/\max H)e^f/\int e^f\)，故为严格压缩。固定类的代表再加常数即给 \(Q=e^f H e^f\) 两边缘均为 \(m\)。作为矩阵或积分核，\(Q\succeq m\otimes m\)，因在 \(Q\) 半内积下对常数一使用 Cauchy。取
\[
 B_0=\int\tau_x |u_x\rangle\langle u_x|\,dm(x).
\]
由 \(0\le G\le1\) 和半正定性，
\[
 1=E_Q[\tau_X\tau_Y G_{XY}]
 \ge E_Q[\tau_X\tau_Y G_{XY}^2]
 \ge\operatorname{Tr}(B_0^2).
\]
末步把 \(\tau_x|u_x\rangle\langle u_x|\) 看作 HS 空间向量并对其每个坐标使用 \(Q\succeq m\otimes m\)。于是
\[
 \int\tau_x\langle u_x,\sqrt T u_x\rangle dm(x)=\operatorname{Tr}(B_0\sqrt T)\le1 .
\]
由 \(P/Q=\tau_X\tau_YG_{XY}\)，G1 左边恰为 \(2\int\log\tau_x dm(x)\)。上式用对数 Jensen 即给第一步。对每只 \(u_x\) 的谱测度再用对数 Jensen，平均后得到 \(S(T)\)。对谱权 \(\lambda_j(T)\) 用 Jensen 于 \(\lambda_j^{-1/2}\) 得第三步，末步用 Cauchy。无穷秩允许上端为无穷。零重叠在 \(P\) 下质量为零。非负有限表有零元时，只要 \(H\) 仍严格正且删掉零列，证明照旧。

最后由 CA6 的对称式，\(E_P[-\log G]=I(A:Y\mid X,c)+E_mD(p(A\mid X,c)\Vert u_X^2)\)，按 \(t,C\) 展开即给 G2。外部只要求自伴半正定，未假设有非负 Gram 平方根。G1 用了 \(0\le G\le1\) 和 \(Q\) 半正定，故 [CA9](Pairing.md) 的匹配外权不适用。这一步也不会把 CA10 的两只不同臂直接并成同一只核。
