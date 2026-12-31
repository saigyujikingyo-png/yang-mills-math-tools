# 只统计真实末号的频率

JX113–121。将 [JX96–102](EXCURSIONS.md) 中未知的预测值进一步消去。每个有限格只要求有限个实路径事件的概率。这给出**可直接由原律的起点、真号和作用测量定义的频率判据**。分支次数是存在性的上端，可能很大。本轮未运行生产抽样。

## 1　实际分支读法

沿 JX94–95。固定 \(B>A,\ n_0=\lfloor D_0^2\rfloor+1\)。令
\[
 b_n=\sqrt n,\quad q_n=e^{-B n},\quad
 n_0\le n\le n_*=\lceil(C_P+A_*)^2 M\rceil .
 \tag{JX113}
\]
这里 \(C_P,A_*\) 覆盖 JX5 的场和中心，故 \(\nu_v\) 在 \(b_{n_*}\) 以外为零。每次先跑原平稳单份路径到 \(v\)，取 JX95 的独立相位。只对同窗且真失配的 \(l\)，按 \(E=[b_n,\infty)\) 取远处的连续段。记共有 \(d_l\) 段。无段时置 \(\widehat R_l(n)=0\)。

有段时，从每个段的入口及出口场 \(U_t\) 按**原单份律**独立延伸 \(v-t\) 共 \(K_{l,n}\) 次，各次读末场 \(U^*\) 的值
\[
 Z_l(U^*)=u_l(U^*)\big(\mathbf1_{\{A(U^*)\ne A'_0\}}
                     +\mathbf1_{\{A(U^*)=A'_v\}}\big)\in\{0,1,2\},
 \qquad K_{l,n}=\left\lceil 32 d_l\,q_n^{-3}\right\rceil .
 \tag{JX114}
\]
初号与末号是第一次运行的两个真号，不在补读时改写。逐段取出口样本均值减入口样本均值，再求和，得 \(\widehat R_l(n)\)。给定原路径和相位，所有延伸条件独立。按 JX99 和单次值方差至多一，
\[
 E[\widehat R_l(n)\mid\text{路径、相位}]=R_l(b_n),\quad
 \operatorname{Var}[\widehat R_l(n)\mid\text{路径、相位}]
           \le 2d_l/K_{l,n},\quad
 \Pr\{|\widehat R_l(n)-R_l(b_n)|\ge q_n/2\mid\text{路径、相位}\}
                                      \le q_n/4 .
 \tag{JX115}
\]
零段时最后两项直接为零。若只要这个误判水平，用 \(O(d_l(1+Bn)q_n^{-2})\) 次也可。确实中心化后各次的对数矩母函数二阶导数是相应倾斜下的方差，仍至多一。积分两次再按独立性相乘，给双侧尾 \(2\exp(-K_{l,n}q_n^2/(16d_l))\)，取 \(K_{l,n}=\lceil16d_l(\log8+Bn)q_n^{-2}\rceil\) 足够。下文两种次数均可用。

记
\[
 p_n(v)=\Pr\left\{A'_v\ne A'_0,\
       \exists l:\ u_l(U_0)u_l(U_v)=1,\ \widehat R_l(n)>q_n\right\}.
 \tag{JX116}
\]
这是包含原路径、独立相位和补读的事件频率。将同一式中的短判据改为 \(R_l(b_n)>z\) 所得概率记作 \(\pi_n(z)\)。由 JX115 并去至多 \(n_D\) 只窗，
\[
 \pi_n(2q_n)-n_Dq_n/4\ \le\ p_n(v)\
                   \le\pi_n(q_n/2)+n_Dq_n/4 .
 \tag{JX117}
\]
补读全部使用原单份随机扩散。没有给 (29) 增添任何一步，也没有把独立延伸的时长算入物理时间。取 \(P=1\) 时不需要从作用推演任何导数，只须初末号、每个读数的原 \(Y\) 和真实续段。

## 2　从事件频率回到原两份

设 \(a_n=\nu_v([b_n,\infty))/\sigma\)。JX96 末行中净变化不超过 \(2q_n\) 的贡献至多 \(2q_n S_D(v)\)，其余按 Cauchy 及同式第二行。因此
\[
 a_n\le 2q_n n_D+\sqrt{2a_n n_D\pi_n(2q_n)}
 \le 2q_n n_D+\frac{a_n}{2}+n_D\pi_n(2q_n),\qquad
 a_n\le C_D(q_n+p_n(v)).
 \tag{JX118}
\]
取有限和
\[
 \mathcal R_{A,B}(v)=\sum_{n=n_0}^{n_*} e^{A n}p_n(v),\qquad
 \mathcal I_A(v)\le C_{A,B,D}\big(1+\mathcal R_{A,B}(v)\big).
 \tag{JX119}
\]
用 JX98 收 \(b^2<n_0\) 的部分，其余按 \(n\le b^2<n+1\) 分组，套 JX118，再用 \(\sum_{n\ge n_0}e^{(A-B)n}<\infty\)。由于几何权和绝对收敛，JX117 的误判不能单独令这张频率表发散。

由 [JX30](LIFT.md) 和 [JX83](SCALAR.md)，固定两份在同一实际次数 \(m=m_A\) 有
\[
 \boxed{\begin{split}
 1-\Gamma_m&\ge
 \frac{c[S_D(m)-C/\sqrt X]_+^2}
  {(1+\epsilon^{-2})(1+\mathcal R_{A,B}(m))+\mathcal P_{A,\epsilon}}
                       -Ce^{-cV},\\
 \frac{S_D(v)^2}{1+\mathcal R_{A,B}(v)}
 &\le C\left[X^{-1}+\left(1+\frac{vL^2}{m\beta^{3/2}}\right)(1-\Gamma_m)
                     +e^{-cV/\beta^{25}}\right].
 \end{split}}
 \tag{JX120}
\]
对 \(P=1\) 首行分子仍可按 JX30 改用 \(C/X\)。首行空间表的测量另见 [JX91](SCALAR.md)。次行完全只用 JX116 和端点，没有空间表、预解式轨迹或条件概率的精确输入。一个足够条件是 \(p_n(v)\le C e^{-B' n}\) 对某固定 \(B'>A\) 一致成立。没有据此假定实际频率满足条件。

## 3　两种真实路径后果

取 [JX101](EXCURSIONS.md) 的任一损失反设。若真实作用差 \(|\Delta Y|/\sqrt V\) 在给定真失配后依概率趋向无穷，这本身就是第一种后果。否则取一条在某固定宽内有正质量下端的子列，由 [JX61](FREQUENCIES.md) 证明中的同一方向及高带二矩得到端点前提。沿此子列，对 (a) 固定任一允许的 \(P\)，对 (b) 取空间表所用的 \(P\)，都有 \(\mathcal R_{A,B}(m)\to\infty\)。故对每个 \(A<C_0<B\)，有逐格 \(n_L\to\infty\) 使
\[
 e^{C_0 n_L}p_{n_L}(m_A)\ \longrightarrow\infty,\qquad
 e^{C_0 n_L}\pi_{n_L}(q_{n_L}/2)\ \longrightarrow\infty .
 \tag{JX121}
\]
的确若 \(\max_n e^{C_0 n}p_n\) 有有界子列，JX119 的和由收敛几何级数上控，矛盾。取最大处，因 \(p_n\le1\) 必有 \(n_L\to\infty\)。第二式再用 JX117。被计数的真失配路径在初末同窗之间经历 JX103 的多层远行和回退，且在远处各段累计提高了对换号及实际末号的预测。JX93 保证单纯的大外出通常就会发生，故 JX116 中的符号和首末号比较不可省略。
