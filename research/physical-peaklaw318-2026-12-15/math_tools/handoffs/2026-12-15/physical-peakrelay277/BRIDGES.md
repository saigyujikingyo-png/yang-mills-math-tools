# 同一只长圆的两组交错片

本页先证有限格不等式。它可以直接使用 [#140 B3、B11 及 §5.1](../physical-bands140/README.md) 的短圆标签。长圆上只需同一空间、同一核、同一个标签函数。首根偏差允许趋零。

## 1　核、报告和结论

在一张真实有限格的 Gauss 空间取正自伴转移，核相对共同片测度 \(dx\) 逐点非负。按 [#118 C2–C3](../physical-coexist118/README.md) 只取校准定义与正圆律，不取原文固定 \(c\) 正下端。记校准核为 \(W_t\)，\(F(t)=\operatorname{Tr}W_t,\ F(1)=F(2)=X\)。所有实际弧都是整步。用 \(\|\cdot\|_2\) 表示核的 Hilbert–Schmidt 范数，\(\circ\) 表示逐点乘。幂、并置和迹都用算子乘法。分点的真密度为
\[
 \frac{1}{F(T)}\prod_{\ell=0}^{r-1}W_{t_\ell}(x_\ell,x_{\ell+1}),
 \quad x_r=x_0,\quad\sum_\ell t_\ell=T .
 \tag{B277.1}
\]
固定整数 \(k\ge2\)，时间 \(T=2ks\)。令 \(h_i(x,y)\) 为同一确定、对称的两端标签的互斥指标，含全部余项组成一份划分。记
\[
 Q_i=W_s\circ h_i,\qquad R_i=W_{2s}\circ h_i .
\]
取一个指标集 \(I_0\)。对 \(i\in I_0\)，给定非负实单位向量 \(f_i\) 和 \(P_i=f_i\otimes f_i\)。无须不同的 \(P_i\) 正交。设
\[
 \begin{split}
 d_i&=\|Q_i-P_i\|_2+\|R_i-P_i\|_2,\qquad
 I=\{i\in I_0:d_i\le(8k)^{-1}\},\\
 D&=1+\big||I_0|-X\big|+|F(2s)-X|+|F(4s)-X|\\
   &\quad+\sum_{i\in I_0}d_i^2+
               \sum_{i\notin I_0}\big(\|Q_i\|_2^2+\|R_i\|_2^2\big).
 \end{split}\tag{B277.2}
\]
取 \(2k\) 张等间距片 \(x_0,\ldots,x_{2k-1}\)。在所有相邻有向弧上均见同一 \(i\in I\) 才报 \(i\)，其余一律报 \(\bot\)。用全部片、只用偶片、只用奇片得到 \(J_F,J_E,J_O\)，都含绕回的末弧。两组单独读完整空间片即可。对任意预选子集 \(I'\subset I\) 再把 \(I\setminus I'\) 并入 \(\bot\)，以下的分歧上端仍成立。

有绝对常数 \(C\) 给出
\[
 \boxed{\begin{aligned}
 \big||I|-X\big|&\le C k^2D,\\
 \max_{a=E,O,F}\left|\Pr(J_a\ne\bot)-X/F(T)\right|&\le C k^2D/F(T),\\
 \Pr\{J_E,J_O,J_F\text{ 未全相同}\}&\le C kD/F(T),\\
 \frac12\le F(T)\Pr(J_a=i)&\le 2\qquad (i\in I,\ a=E,O,F),\\
 \sum_{i\in I}\left(F(T)\Pr(J_a=i)-1\right)^2&\le C k^2D.
 \end{aligned}}\tag{B277.3}
\]
质量两行和最后两行在合并前使用。特别，\(k^2D=o(X)\) 时给定非空的标签到 \(I\) 上均匀律的 \(\chi^2\) 至多 \(C k^2D/X\)。任意同号合并都只会减少分歧。这里得到的是整号相等，因而也包括二值报告 \(1_{\{J_a\ne\bot\}}\)。

## 2　为何短圆只付常数

在 [主稿 A277.1–3](README.md) 的同一 S1 历史，取 \(1/4\le s\le1\)。用 #140 B11 取四分之一短圆的对称硬标签，\(H_i=W_{1/4}\circ h_i\)。由该稿 B3 及 §5.1，\(I_0\) 是 \({\bf1}_{(1/2,\infty)}(H_i)\) 恰为一维的指标，\(P_i\) 取此投影。核的逐点非负性允许取 \(f_i\ge0\)。有
\[
 |I_0|=X+O(1),\quad
 \sum_{I_0}\|H_i-P_i\|_2^2+\sum_{i\notin I_0}\|H_i\|_2^2=O(1).
 \tag{B277.4}
\]
具体地，B11 给 \(0.74\le Xp_i\le1.26\)，若 B3 所给的投影秩 \(r_i\ne1\)，则
\(1+r_i\le C(\sqrt{Xp_i}-\sqrt{r_i})^2\)。
因此坏号数量与总秩均为 \(O(1)\)，坏核的平方和由其到谱投影的平方和及总秩控制。对 \(u=s,2s\)，
\[
 \sum_i\|W_u\circ h_i-H_i\|_2^2
       = F(2u)-2F(u+1/4)+F(1/2)=O(1).
\]
各固定时长的公共主项是 \(X\)，见 A277.2。因而 \(D=O(1)\)，常数可对本页的 \(s\) 一致。用到了同一真实原片基底中的划分。两份同谱矩阵不能在这个等式中各用自己的端点。

此处输入可进一步减弱到 B277.2 本身。只要平方和与秩缺口的实测费用为 \(D\)，下面的有限格证明都保留这个量。B277.4 是调用既有纸面结论的一步。

## 3　逐号幂及总质量

对 \(J=Q_i\) 或 \(R_i\) 令 \(\delta=\|J-P_i\|_2\)，\(u_i(J)=\langle P_i,J-P_i\rangle_2\)。先用 \(i\in I\)。若 \(2\le r\le2k\)，按 \(P_i+(J-P_i)\) 展开，在有至少两个误差因子的每一词上用两次二范数和其余算子范数，有
\[
 \left|\operatorname{Tr}J^r-1-r u_i(J)\right|
       \le \sum_{j=2}^r\binom rj\delta^j\le C r^2\delta^2 .
 \tag{B277.5}
\]
核 \(J\) 自伴但未必正半定。其最大根 \(\rho\in[1-\delta,1+\delta]\)，其余根的平方和至多 \(\delta^2\)。后一点由最佳秩一逼近，或把 \(\|J-P_i\|_2^2\) 展开后用 \(\langle f_i,J f_i\rangle\le\rho\) 得到。故
\[
 \tfrac12\le\operatorname{Tr}J^r\le2,\qquad
 \|J^l-\rho^lP_i\|_2\le C\delta\quad(1\le l\le2k).
 \tag{B277.6}
\]
确实 \(2k\delta\le1/4\)，其余根的绝对 \(r\) 次幂和至多 \(\delta^r\)。设最高投影为 \(P_i'\)，有 \(\|J-\rho P_i'\|_2\le\delta\)，故 \(\|P_i'-P_i\|_2\le3\delta\)。在第二式中先保留 \(\rho^l\)，避免在换投影时多付 \(l\)。这些估计不要求 \(P_i\) 是 \(J\) 的谱投影。

为了对齐一阶项，先在 \(I_0\) 上用逐点互斥性。取 \(J_i=Q_i\) 或 \(R_i\)，相应 \(u=s\) 或 \(2s\)，则
\[
 2\sum_{i\in I_0}u_i(J_i)
   = F(2u)-|I_0|-\sum_{i\notin I_0}\|J_i\|_2^2
     -\sum_{i\in I_0}\|J_i-P_i\|_2^2 = O(D).
 \tag{B277.7}
\]
删去 \(d_i>1/(8k)\) 的至多 \(64k^2D\) 个指标，带符号和的绝对变化至多 \(8k\sum d_i^2\)。由 B277.1，
\[
 F(T)\Pr(J_F=i)=\operatorname{Tr}Q_i^{2k},\qquad
 F(T)\Pr(J_E=i)=F(T)\Pr(J_O=i)=\operatorname{Tr}R_i^k .
\]
代入 B277.5–7 得 B277.3 的所有质量估计。特别，\(|\operatorname{Tr}J^r-1|\le C r\delta\) 给最后一行。若把 B277.7 的一次项逐号先取绝对值，则只能保证 \(O(\sqrt{XD})\) 级别。

## 4　用一次分割的正性压低两组分歧

粗弧由两条细弧组成。定义
\[
 A_i=(1-h_i)\circ Q_i^2,\qquad
 B_i=h_i\circ(R_i-Q_i^2),\qquad
 R_i-Q_i^2=B_i-A_i .
\]
这两核都逐点非负。第二核用的是 \(0\le Q_i\le W_s\) 逐点及 \(W_s^2=W_{2s}\)。定义 \(I_1=\{i\in I_0:d_i\le1/2\}\)。在 \(I_1\) 上
\[
 \begin{split}
 \|A_i\|_2+\|B_i\|_2&\le C d_i,\qquad
        0\le\langle A_i,P_i\rangle_2\le C d_i^2,\\
 \sum_{i\in I_1}\langle B_i,P_i\rangle_2&\le C D .
 \end{split}\tag{B277.8}
\]
第一行由 \(\|Q_i^2-P_i\|_2\le(2+d_i)d_i\) 和
\(\|(1-h_i)\circ P_i\|_2\le\|P_i-Q_i\|_2\) 得到。对第二行只在 \(I_1\) 上求和，按 B277.7 从 \(I_0\) 删掉 \(d_i>1/2\) 仅付 \(2\sum d_i^2\)。又
\[
 \langle B_i,P_i\rangle_2
     =\langle A_i,P_i\rangle_2+u_i(R_i)-2u_i(Q_i)
             -\|(Q_i-P_i)f_i\|^2 .
\]
这证明第二行。每一项 \(\langle B_i,P_i\rangle_2\) 非负，因而可无损限制到 \(I\)，甚至到它的任意子集。若一开始就只在 \(I\) 上估计一次差，会多付 \(k\)。

固定一处偶片到相邻偶片的粗弧。给定整圈细弧都报 \(i\)，在该处粗弧报错的**未归一联合质量**恰为
\(\langle A_i,Q_i^{2k-2}\rangle_2\)。整圈偶片弧都报 \(i\)，该处两细弧未全报 \(i\) 的未归一联合质量恰为
\(\langle B_i,R_i^{k-1}\rangle_2\)。因为只积去这处中点时，未筛选核为 \(W_{2s}\)，两细弧都报同号时为 \(Q_i^2\)。两个方向都保留真实补弧。由 B277.6、B277.8，
\[
 \sum_{i\in I}
 \left(\langle A_i,Q_i^{2k-2}\rangle_2+
             \langle B_i,R_i^{k-1}\rangle_2\right)\le C D .
 \tag{B277.9}
\]
具体地，替换每个幂时的余项至多为 \(C d_i^2\)，首项中各 \(\rho^l\le e^{1/4}\) 可用正性提出。对 \(k\) 处求并，得到 \(\Pr(J_E\ne J_F)\le C kD/F(T)\)。再用奇片即证 B277.3。这一步还包括某组报 \(\bot\) 的情形。

**单处重抽。** 把 \(J_F\) 中的一对连续细弧改成一条粗弧，其他弧仍读细标记，所得 \(J_*\) 不读中点或这两段的内部。上面反向一项相应改为 \(\langle B_i,Q_i^{2k-2}\rangle_2\)，同样有
\[
 \Pr(J_F\ne J_*)\le C D/F(T).
 \tag{B277.10}
\]
任意保平衡、仅改动这条预定开粗弧的重抽，前后 \(J_F\) 错配至多两倍此值。位置在更新前独立选取仍可平均。若位置在看过场以后才选择，则需对可选位置求并，不能自行撤掉 \(k\)。

## 5　长圆上的条件片律

令 \(\nu_i(dx)=f_i(x)^2dx\)，采用 \(H^2(p,q)=\int(\sqrt p-\sqrt q)^2\)。任取 \(a=E,O,F\)，取该组实际读的 \(r=k,k,2k\) 张片。则
\[
 \sum_{i\in I}\Pr(J_a=i)\,
 H^2\left({\cal L}(\mathbf x_a\mid J_a=i),\,\nu_i^{\otimes r}\right)
                  \le C kD/F(T).
 \tag{B277.11}
\]
对各号保留真实概率。将 \(J\) 取为相应的 \(R_i\) 或 \(Q_i\)，\(\bar J=J/\rho\)，则 \(\|\bar J-P_i\|_2\le C d_i\)，
\(0\le1-\langle P_i,\bar J\rangle_2\le C d_i^2\)。末式因最高单位向量与 \(f_i\) 的夹角正弦至多 \(C d_i\)，其余特征值绝对值至多一。令 \(\Phi=\sqrt{\bar J\circ P_i}\) 逐点开方。由 \(|\sqrt{xy}-y|\le|x-y|\)，
\[
 \|\Phi-P_i\|_2\le C d_i,\qquad
 2\langle P_i,\Phi-P_i\rangle_2
      =\langle P_i,\bar J-P_i\rangle_2-\|\Phi-P_i\|_2^2
      \ge-C d_i^2 .
\]
于是 \(\Phi\) 最大根至少 \(1-Cd_i^2\)，其余根平方和至多 \(C d_i^2\)。其二范数平方为 \(\langle P_i,\bar J\rangle_2\le1\)，所以奇次幂中的负根损失也至多 \(C d_i^2\)。从而 \(\operatorname{Tr}\Phi^r\ge1-C r d_i^2\)（若右侧非正直接用正核）。B277.1 给出的亲和度恰为
\[
 \operatorname{Tr}\Phi^r/\sqrt{\operatorname{Tr}\bar J^r}
       \ \ge\ 1-C r d_i^2 ,
\]
分母等于 \(1+O(d_i^2)\)。按 B277.3 加权、求和即得 B277.11。这里允许 \(r\) 增长而不乘 \(C^r\)。两分点之间仍可补入真条件桥，补桥不会增加距离。没有声称给定一个标签后整条场逐边独立。

## 6　平衡桥和可检验的维数

设 \(F(T)\asymp X,\ D=O(1),\ k^2=o(X)\)。置
\(P_a^{\rm cond}g=E(g\mid\mathbf x_a)\)，\(a=E,O\)，
\(\mathcal H=\tfrac12(P_E^{\rm cond}+P_O^{\rm cond})\)。
每次更新重抽保留组之间的全部原条件桥。若任意同一合并的二值报告 \(B_E,B_O\) 边缘为 \(p\in[\epsilon,1-\epsilon]\)，则
\[
 \begin{split}
 \tfrac14-\operatorname{Cov}(B_E,B_O)
       &=(p-\tfrac12)^2+\tfrac12\Pr(B_E\ne B_O),\\
 \operatorname{gap}(\mathcal H)
       &\le\frac{\Pr(B_E\ne B_O)}{2p(1-p)}\le C_\epsilon k/X.
 \end{split}\tag{B277.12}
\]
两组同分布由原圆平移。第二行用 \(B_O\) 作 \(P_O^{\rm cond}B_E\) 的平方损失竞争者。以 B277.10 同理，单处开弧更新或独立选处的可逆混合的谱隙至多 \(C_\epsilon/X\)，使用 \(J_F\) 的同一合并，前提是其报告边缘也离开零和一。

还可检验整个辅助谱。令 \(p_i=\Pr(J_E=i)\)，则 \(g_i=1_{\{J_E=i\}}/\sqrt{p_i}\) 正交，用 \(1_{\{J_O=i\}}/\sqrt{p_i}\) 作竞争者，有
\[
 \sum_{i\in I}\langle g_i,(1-\mathcal H)g_i\rangle
        \le C F(T)\Pr(J_E\ne J_O)\le CkD .
\]
因此对每个 \(\eta>0\)，
\[
 \dim{\bf1}_{[0,\eta]}(1-\mathcal H)\ \ge\ |I|-CkD/\eta .
 \tag{B277.13}
\]
把正交向量在 \((\eta,\infty)\) 上的投影平方和用能量除 \(\eta\) 支付即可。去掉常数再减一。取 \(\eta=A k/X\) 且 \(A\) 充分大得到正比例维数。相同证明对 B277.10 的单弧可逆热浴混合将右侧最后的 \(k\) 去掉。这里的时间全属抽样过程。真实 Gauss 能窗的结论另见主稿 §5。
