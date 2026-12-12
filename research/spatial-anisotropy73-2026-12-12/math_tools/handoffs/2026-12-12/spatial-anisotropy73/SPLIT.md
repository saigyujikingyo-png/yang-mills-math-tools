# 三阶项的分离

在 [第 72 轮 (1)–(12)](../spatial-shape72/REDUCE.md) 的假设下，保持
\(u=\sqrt\kappa,\ \kappa=(\beta V)^{-1/3},\ \tau=\sqrt V u^3,\ L=\beta^{o(1)}\)。
每次只计算固定有限阶的系数。用
\[
 K=-\Delta_x/2,\quad Q=\tfrac12\sum_{i<j}|[x_i,x_j]|^2,\quad
 H=K+Q,\qquad {\cal V}_L=-C_{\rm Ad}\sum_i D_i|x_i|^2.
\]
\(D_i\) 是 [SECOND (16)](../spatial-shape72/SECOND.md) 的有符号形状系数。当前群为任意紧连通单 Lie 群。

## 1　慢磁项与时间切分

若 \(X,Y\) 是两个反 Hermitian 李代数元素，\(P\) 为群交换子，矩阵内积为归一实 Hilbert–Schmidt 内积，真面价是
\[
 1-\operatorname{Re}\operatorname{tr}(P)/\dim\rho
       =\tfrac12\|[e^X,e^Y]\|^2.
\]
记 \(j(z)=\sinh(z/2)/(z/2)\)。由一次 Duhamel 公式，
\[
 [e^X,e^Y]=e^{Y/2}j(\operatorname{ad}Y)
       \big(e^{X/2}j(\operatorname{ad}X)[X,Y]e^{X/2}\big)e^{Y/2}.
\]
\(j(\operatorname{ad}X)=I+\operatorname{ad}(X)^2/24+\cdots\)，伴随作用的无穷小生成元为反对称。中间左右各自乘 \(e^{X/2}\) 对矩阵范数等距。把 \(X,Y\) 同时按 \(\kappa\) 缩放，模平方的六次项仅需保留一次 \(j-I\)，其中另一个等距变换可代常项。各自反号不改变模平方，故余项始于八次。于是常边的整片作用为
\[
 \begin{split}
 \beta S(e^{\widehat{\kappa x}})&=\kappa Q(x)+\kappa^3 Q_6(x)+O_{x}(\kappa^5),\\
 Q_6(x)&=-\tfrac1{24}\sum_{i\ne j}|[x_i,[x_i,x_j]]|^2 .
 \end{split}                                                        \tag{1}
\]
相减能级时不能将它与快谐振子的背景势混同。

对称时间切分的形式对数给
\[
 \begin{split}
 -\log(e^{-\kappa Q/2} e^{-\kappa K} e^{-\kappa Q/2})
  &=\kappa H+\kappa^3 C_{\rm t}+O(\kappa^5),\\
 C_{\rm t}
  &=\tfrac1{24}[Q,[Q,K]]-\tfrac1{12}[H,[Q,K]]
    =-\tfrac1{24}|\nabla Q|^2-\tfrac1{12}[H,[Q,K]] .
 \end{split}                                                        \tag{2}
\]
第一行可由逐词乘到三次求对数得到，形式取逆对应变号，偶次消失。在任一 \(H\) 的整个本征簇内，最后一个对易子压缩后为零。即使在多重简并时也成立。用 \(Q+\kappa V_1+\kappa^2 V_2\) 替换 \(Q\)，主项变为 \(\kappa H+\kappa^2 V_1+\kappa^3 V_2\)，(2) 的三次项不变，未写出部分现在从四次开始。

## 2　平直电核和磁 Hessian

暂按 [REDUCTION §1](../small-coulomb73/REDUCTION.md) 用平直规约电核作系数分类，稍后恢复真核。快速变量在 Lebesgue 范数中。记原磁作用在常边 \(q\) 上的快 Hessian 为 \(D(q)\)，正定仅要求固定 \(L\) 下的原点邻域。\(g_1\) 为快坐标的标准 Gaussian 卷积，正平方根仍为 Gaussian 卷积，记
\[
 W(q)=\Lambda^{-1/2}g_1^{1/2}e^{-z^*D(q)z/4},\quad
 B_m(q)=W(q)^* W(q),\quad
 B_m(q)\psi_q=\lambda(q)\psi_q,\quad
 \|\psi_q\|=1,\qquad a_q=W(q)\psi_q/\sqrt{\lambda(q)} .
 \tag{3}
\]
\(\psi_q\) 是正首态。特别 \(\lambda(0)=1\)。
注意 \(\psi_q\) 与 \(a_q\) 是两族不同的归一化向量。
先只保留常边磁作用和磁 Hessian，完整双侧核在形式计算中就是
\[
       e^{-\beta S(e^{\widehat q})/2}
       W(q)^* e^{-\kappa K} W(q) e^{-\beta S(e^{\widehat q})/2},
        \qquad q=\kappa x.                                          \tag{4}
\]
因为 \(e^{-\kappa K}\) 只对慢变量作用，中间的两份快平方根可以合并，慢卷积前后的磁因子由各自端点决定。

实正首态的 Taylor 系数由简单首值和约化逆给出，均为快高斯乘多项式。绕原点对整族同时转动等变。取将 \(\psi_0\) 送至 \(\psi_q\) 的正交旋转，它在两向量正交补上为恒等，可写为 \(I+A+A^2/(1+\langle\psi_q,\psi_0\rangle)\)，
\(A=|\psi_q\rangle\langle\psi_0|-|\psi_0\rangle\langle\psi_q|\)。旋转后的 (4) 在快首态与补空间之间的耦合从 \(\kappa^2\) 开始。确实卷积换成单位时，(4) 在这组坐标中对角分块。第一阶 \(-\kappa K\) 且冻结 \(W(0)\) 时同样无交叉，任何 \(x\) 导数击中 \(q=\kappa x\) 的依赖都会多付至少一阶。因此非对角块从四次才以两次回返影响慢块，三次以内可以直接压缩。

压缩在 \(\psi_q\) 的两端，(4) 等于
\[
    e^{-U(x)/2}\langle a_q,e^{-\kappa K}
                  (a_q\,\cdot)\rangle e^{-U(x)/2},
    \qquad U(x)=\beta S(e^{\widehat q})-\log\lambda(q).
\]
背景方向逐轴反射使 \(-\log\lambda(q)\) 无奇次，故
\(U=\kappa Q+\kappa^2 V_m+\kappa^3 Q_6+O(\kappa^4)\)，
\(V_m\) 是平直电核版本的二次贡献。中间核的附加因子
\(\langle a_{\kappa x},a_{\kappa x'}\rangle
=1-\|a_{\kappa x}-a_{\kappa x'}\|^2/2\)，对 \(x'=x+u\xi\) 积分。三次项只需要一阶导数的平方。因而负对数多出
\[
      \kappa^3 c_{\rm BH},\qquad
      c_{\rm BH}=\tfrac12\sum_{i,a}\|\partial_{q_{ia}}a_q|_{q=0}\|^2 .
                                                                    \tag{5}
\]
这里用的是两半磁权内的向量。系数与慢态无关。所有这些运算可在各固定 \(L_i\) 的形式核上识别，再按原 Taylor 系数的多项式界使用。没有把 \(D(q)\) 延为所有 \(q\) 上的正定矩阵。

## 3　快磁的非二次项

设 \(S_j(z)\) 为 \(S(e^z)\) 在快空间、零常边背景上的 \(j\) 次齐次项。对任意常背景，快变量一次项由平移不变性消失。故在各端的指数上，除 (4) 外的首项为 \(-\tau S_3(z)/2\)，下一项为 \(-\tau^2 S_4(z)/2\)，另有三次项的背景导数，起于 \(u^5\)。所有只含一次三次顶点而其余只含快二次顶点的项，按 \(z,z'\) 同时反号为奇，真空压缩是零。这也包括平移 \(x'=x+u\xi\) 作用于三次顶点的背景系数。两次三次顶点在 \(u^6\) 阶时其余背景和慢步都只需取零阶。

以 \(B=B_m(0)\) 表快首值归一核，\(\mathscr R\) 为 [REDUCE (8)](../spatial-shape72/REDUCE.md) 的正约化逆，以下作用在 Lebesgue 空间。
\[
 A_3=-\tfrac{\sqrt V}2 S_3,\qquad
 A_6=V(-S_4/2+S_3^2/8),\qquad C_3=A_3B+BA_3 .
\]
按二次回返式，在 \(u^6=\kappa^3\) 阶的慢转移上恰增加常数项
\[
   c_{\rm m}=\langle\psi_0,
   (A_6 B+B A_6+A_3 B A_3+C_3\mathscr R C_3)\psi_0\rangle .          \tag{6}
\]
其负对数贡献为 \(-c_{\rm m}\)。确实作 (3) 的旋转之后，快慢耦合先出现于 \(u^3\) 的 \(C_3\)，别的非对角项均在 \(u^4\) 或更高。故到 \(u^6\) 仅有上述一次回返。这与把三次作用的平方按两个端点分开计费一致。等价写法为
\[
  c_{\rm m}=V\left\{-\langle S_4\rangle_\mu
   +\tfrac12\langle S_3\psi_0,(I+B)\mathscr R S_3\psi_0\rangle\right\}.
\]
\(S_3\) 为奇，等价式无需补去均值。每个固定空间可由至多三次的 Hermite 分量和快频率表计算此量。

## 4　合回真电核

写 \(P_E\) 是 \(H\) 的整个固定本征簇，\(R_E=(H-E)^{-1}\) 在其补空间上取逆并在原簇上取零。设
\[
 \begin{split}
 {\cal J}_{ia}&=\langle[e_a,x_i],\nabla_{x_i}\rangle ,\\
 {\cal A}&=Q_6-|\nabla Q|^2/24-\tfrac1{24}\sum_{i,a}{\cal J}_{ia}^2,\qquad
 c_L=c_{\rm BH}-c_{\rm m}-c_F .
 \end{split}                                                        \tag{7}
\]
\({\cal J}_{ia}\) 为实反对称微分，最后一项是非负型。\(c_F\) 在 [REDUCTION (E15)](../small-coulomb73/REDUCTION.md) 给出。

[第 72 轮 (11)](../spatial-shape72/REDUCE.md) 的矩阵到第三阶为
\[
 \boxed{\quad
  \mathsf D^{[3]}_{E,L}=
   \kappa E I+\kappa^2 P_E{\cal V}_L P_E
    +\kappa^3\big[c_L I+
       P_E({\cal A}-{\cal V}_L R_E{\cal V}_L)P_E\big].
 \quad}                                                            \tag{8}
\]
用该矩阵的有序本征值估计真实 \(-\log(\lambda_{b,\chi}^{[E]}/\Lambda)\)，误差为
\(O_E((1+L)^{C_E}\kappa^4)\)。对不同簇的能量差，标量 \(c_L\) 整项抵消。

核对消元选择如下。平直电的 (3) 旋转在 \(u^2\) 正好是 [REDUCE §1](../spatial-shape72/REDUCE.md) 的 \(S_2\)，因 \(\psi_q\) 的一次变化由补空间预解给出。在 \(u^3\) 阶也采用无对角块的同一个生成元。若两组形式酉变换把快空间分离到所需阶数，它们的相对变换在该阶内保持分块。否则相对变换的首个交叉块与 \(B\) 对易，和 \(1-B\) 在快补空间可逆矛盾。两种算法的慢旋转至早从 \(u^4\) 开始，故改变 \(u^6\) 负对数只能添 \([H,S]\)，压入 \(P_E\) 即消失。于是对各簇可用 (2)–(6) 得平直电贡献。

恢复真实电项依 [REDUCTION (E9)–(E17)](../small-coulomb73/REDUCTION.md)。二阶增加 \(V_e\) 使 \(V_m+V_e={\cal V}_L\)。三阶增加角向算子和 \(-c_F\)，含商度量的中点变化，故 (5) 使用平直 \(W(q)\) 即可。最后由慢消元的 \(-R_E{\cal V}_L P_E+\mathrm{adjoint\ term}\) 或直接配方，二阶慢耦合的回返恰为 \(-P_E{\cal V}_L R_E{\cal V}_L P_E\)。此处必须先合并电、磁势再平方；其余对易子在压缩后为零。这证明 (8)。
