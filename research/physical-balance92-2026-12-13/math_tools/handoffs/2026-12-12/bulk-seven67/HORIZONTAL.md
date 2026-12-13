# 规范不变扩散的时间面估计

接 [WEIGHT (812)](WEIGHT.md)。\(X=A\)，\(\epsilon=a^2s^2>0,\ u=(A+\epsilon)^{-1}G\)。对光滑 \(u\)，由 [EDGE (804)](EDGE.md)，混合导数平方非负。余下只需按场逐点估计共面 Hessian。对每根边 \(e\)，令 \(\dot U_e\) 为以原度量把
\[
                     \beta^{-1/2}b_e\nabla_e u
\]
看成的实际矩阵切向量。以 \(l_e=\dot U_eU_e^*\)、\(r_e=U_e^*\dot U_e\) 表示同一向量在起端、末端的坐标。令 \(p^2=\sum_{e\ {\rm spatial}}\|\dot U_e\|^2,\ q^2=\sum_{e\ {\rm temporal}}\|\dot U_e\|^2\)，则 \(E_\omega(p^2+q^2)=L^2\)。本文使用实值 \(G,u\)，对复值分成实、虚两项。

## 1　任意源的常数

设时间面的下上空间边为 \(U,V\)，左右时间边为 \(W,Z\)，均取正向。写 \(H_{ij}\) 表该面价在对应两根边上的混合导数，按以上切向量取值。只计时间坡上的面。用 [WEIGHT](WEIGHT.md) 的 \(c=\cosh\eta-1,\ \alpha\le1/4\)。由 (804) 及其混合项的范数上端，
\[
 \begin{split}
    {\cal E}&\ge 2c E_\omega\, {\cal Q},\\
    {\cal Q}&=\sum_{\rm faces}
       \big[H_{UV}+\alpha(H_{UW}+H_{UZ}+H_{VW}+H_{VZ})\big]
                   \ge -p^2-\sqrt{3}\,p q
                   \ge -\tfrac32(p^2+q^2).
 \end{split}                                                       \tag{817}
\]
这里每空间边至多属于两个所计面，时间边至多六个。四个交叉绝对值之和按面用
\((\|\dot U\|+\|\dot V\|)(\|\dot W\|+\|\dot Z\|)\)，再按所有面 Cauchy，总和至多 \(4\sqrt3 p q\)。故 (810) 的任意源常数成立。

## 2　实际面价的代数

标 \(P=UZ,\ Q=WV\)，面价为 \(1-\operatorname{Re}\operatorname{tr}(P Q^*)\)，迹取归一。设
\[
  A_0=\dot U Z,\qquad B_0=W\dot V,\qquad
     T_P=l_W P-P r_Z,\qquad T_Q=l_W Q-Q r_Z .
\]
记双向量 \({\bf x}=(A_0,B_0),\ {\bf t}=(T_P,-T_Q)\)，\(J\) 交换两个分量。双向量对全体坡面直和，内积为指定表示的归一实 Hilbert–Schmidt 内积。逐面有
\[
 \begin{split}
   H_{UV}&=-\langle A_0,B_0\rangle,\\
   H_{UW}+H_{UZ}+H_{VW}+H_{VZ}
               &=-\langle A_0,T_Q\rangle+\langle B_0,T_P\rangle,\\
   {\cal Q}&=-\tfrac12\langle J{\bf x},{\bf x}-2\alpha{\bf t}\rangle,
   \qquad
   \|{\bf x}\|^2\le2p^2,\quad\|{\bf t}\|^2\le24q^2 .
 \end{split}                                                       \tag{818}
\]
例如 \(H_{UZ}=-\langle \dot U\dot Z,Q\rangle=\langle A_0,Qr_Z\rangle\)，由 \(r_Z\) 反自伴得到。\(H_{VW}=\langle B_0,l_W P\rangle\)。另外两项是不同路径的一次导数内积取负。每面的 \(\|T_P\|^2+\|T_Q\|^2\le4(\|\dot W\|^2+\|\dot Z\|^2)\)，即得末行。无须把 \(P,Q\) 作近单位展开。

## 3　规范散度

假定 \(G\) 规范不变。原 \(A\) 与每个顶点规范变换对易，预解式所得 \(u\) 也规范不变。对每个顶点 \((x,t)\)，沿该点的无穷小规范变换求导。令 \(D_{\rm sp}(x,t)\) 为该点空间出边的 \(l_e\) 之和减去入边的 \(r_e\) 之和。把未加权梯度的散度零乘以该时间站点的权 \(b(t)=e^{\eta d(t)}\)，得
\[
  D_{\rm sp}(x,t)
        =-\frac{b(t)}{b(t+1/2)}l_{x,t}
                    +\frac{b(t)}{b(t-1/2)}r_{x,t-1}.             \tag{819}
\]
右边只留**已加权的**两根时间边，半步下标仍按原步数。两个比值都至多 \(e^{\eta/2}\)。因所有分量留在同一顶点的 Lie 代数，(819) 是向量等式。

记 \(\chi_t\) 在整段 \([t,t+1]\) 位于任一坡上时为一，在平台时为零。则
\[
 \begin{split}
 \langle{\bf x},{\bf t}\rangle
   &=\sum_{x,t}\left\langle D_{\rm sp}(x,t),
                \chi_t l_{x,t}-\chi_{t-1}r_{x,t-1}\right\rangle\\
   &\ge -4e^{\eta/2}q^2 .
 \end{split}                                                       \tag{820}
\]
为核对首行，下空间边对 \(T_P\) 给
\(\langle l_U,l_W\rangle-\langle r_U,l_Z\rangle\)，因为 \(Zr_ZZ^*=l_Z\)。上空间边对 \(-T_Q\) 给
\(-\langle l_V,r_W\rangle+\langle r_V,r_Z\rangle\)。每个整时间层的全部空间键都计入，故可在各顶点收齐 (820)。平台两端的系数无需另补。由 (819)，首个向量场的总平方范数不超过 \(4e^\eta q^2\)，第二个不超过 \(4q^2\)，得末行。

将 (820) 代入 (818)，以 \(\alpha\le1/4\) 得
\[
 \begin{split}
  {\cal Q}
     &\ge-\tfrac12\sqrt{2}\,p
                 \sqrt{2p^2+(4e^{\eta/2}+6)q^2}\\
     &=-p\sqrt{p^2+b q^2}
          \ge-\frac{b}{2\sqrt{b-1}}(p^2+q^2),
                       \qquad b=3+2e^{\eta/2}.
 \end{split}                                                       \tag{821}
\]
最后最大化 \(x^2+b x(1-x)\) 于 \(0\le x=p^2/(p^2+q^2)\le1\)。这就给出 (811) 第二行。其二次常数为 \(5/4\)，不要求小曲率、剔除大场、统一的原边条件 Poincaré 或预设质量隙。

## 4　单靠面价与水平约束的限制

(821) 的二次系数在这里所用的逐场假设下可以达到。取 \(SU(2)\) 基本表示，四个格周期为偶数，时间边全为 \(I\)。把第一方向的所有空间键以及第二方向从偶数 \(x_2\) 出发的空间键标为负类，其他为正类。每站相接的六根空间键恰好各类三根。负类令键为 \((-1)^t I\)，正类令键为 \(I\)。所有切向量取同一单位 Lie 方向，记
\(h(x,t)=(-1)^{x_1+x_2+x_3+t}\)。加权极限 \(\eta=0\) 下，时间边的左向量取 \(h\) 倍该方向，空间方向取 \(c h\) 倍该方向，负类 \(c=-1\)，正类 \(c=1/3\)。逐站散度因 \(3(-1)+3(1/3)+2=0\) 消失。对每个时间面，\(H_{UV}\) 的下上项和四交叉项的四分之一之和为
\[
        -c^2+c=-2\quad\text{负类},\qquad
         c^2-c=-2/9\quad\text{正类}.
\]
按全部时间面平均，每站分别有 \(3/2\) 面负类、\(3/2\) 面正类，故每站得 \(-10/3\)，对应总范数平方 \(8/3\)，该比为 \(-5/4\)。把坡外平台长度固定、两坡长度增大也给同一个极限比数。

这个例子仅检验逐场水平约束。恰在中心背景，真正规范不变标量的一阶导数还受稳定子限制。若需避开这一退化，可选 \(U(1)\) 的同一价函数验证逐场水平向量问题，或只将上例视作二次型上的代数限制。本页未由该背景构造出原 Wilson 平衡下的慢模。要再降扩散常数，可以继续使用 (804) 中尚未动用的混合二阶导数平方或原积分律。
