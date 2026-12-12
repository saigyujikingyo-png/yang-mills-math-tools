# 反序成对与辛群的一对角权

取 \(C_r,\ r\ge3\) 或 \(D_r,\ r\ge4\)。取单连通覆盖的闭室和一条轴，沿用 [SPIN](../small-coulomb81/SPIN.md) 的实角和
\[
      k=r+1\quad(C_r),\qquad k=r-1\quad(D_r),\qquad
      c=\sqrt{V}/(L_i\sqrt{C_{\rm ad}}),\quad
                          C_{\rm ad}=4k/\gamma ,
\]
其中 \(\gamma\) 乘欧氏平方给原内积。本页的中心步是加 \(\pm\pi\) 到每个坐标再折回的步，在 \(D_r\) 包括两个自旋步。写 \(\Phi=\Phi_i\)，\(P_0=\Phi(\pi)\)，\(J_0,T_0\) 如 [PRICE (D1)](../small-coulomb81/PRICE.md)，且 \(T=cT_0\)。

## 1　成对后的动能和势

令 \(y_j=\operatorname{dist}(x_j,2\pi\mathbb Z)\)，按非增次序。折叠、排序不增速。在每一个中心步下，
\(y_j\mapsto\pi-y_{r+1-j}\)。把外侧两个逐次配成一对，奇秩余正中的单项。每对和单项分别写成
\[
     p=y_j+y_{r+1-j},\quad d=y_j-y_{r+1-j},
         \qquad\text{或}\qquad p=2y_{(r+1)/2}.
\]
各自都满足扭转条件 \(p\mapsto2\pi-p\)，各对的 \(d\) 保持不动。\(d\le\min(p,2\pi-p)\)。一对的动能为
\(c^2 k(\dot p^2+\dot d^2)\)，单项的动能为 \(c^2 k\dot p^2/2\)。这从 \(2c^2 k\sum\dot y_j^2\) 逐项换元得出，速率按实际时长计算。

记全部根的势为 \(U\)，正负根均计。对一对写
\[
    A=\Phi(p),\quad D=\Phi(d),\quad C_\pm=\Phi(p\pm d),\qquad
    V_{\rm pair}=r(A+D)+(k-r/2)(C_++C_-).
\]
单项写 \(V_{\rm mid}=k\Phi(p)\)。有精确分解
\[
 U=\sum_{\rm pairs}V_{\rm pair}
        +{\bf1}_{r\ {\rm odd}}V_{\rm mid}+\mathcal R,\qquad
                    \mathcal R\ge0 .                              \tag{E14}
\]
具体地，用 [SHAPE (P3)](../small-coulomb76/SHAPE.md) 的正和
\(\Phi(t)=\sum_{n\ge1} a_n(1-\cos nt)\)。在一个谐波中记 \(u_j=\cos(ny_j)\)，均值为 \(\bar u\)。直接对根求和，\(U/(2a_n)\) 的这一项为
\[
           k\sum_j(1-u_j^2)+r\sum_j(u_j-\bar u)^2 .
\]
对上述每组 \(B\) 令 \(\bar u_B\) 为组均值。方差的组内部分给一对
\((u_j-u_{r+1-j})^2/2\)，与第一项合并、恢复二倍，恰给 (E14) 的 \(V_{\rm pair},V_{\rm mid}\)。组间部分为
\[
       \mathcal R=2\sum_{n\ge1}a_n
              \sum_{B<B'} |B|\,|B'|\,(\bar u_B-\bar u_{B'})^2.     \tag{E15}
\]

对 \(D_r\) 有 \(V_{\rm pair}\ge2k\Phi(p)\)。确实 \(C_++C_-\ge 2A-2D\)，逐谐波可见，代回还留下 \(2D\)。因此 \(D_r\) 的每对均能用一维标量，角 \(d\) 方向的动能可略去。对 \(C_r\) 有 \(V_{\rm pair}\ge r\Phi(p)\)，但这里需要更精确的权。

## 2　\(C_r\) 的配对权

在本节令 \(k=r+1\)，用 \(V_*=V_{\rm pair}\) 和
\[
   Q_*=2k,\qquad S_*=cQ_*J_0,\qquad b_*=\frac{r+1}{r}.
\]
对 \(0<q\le 2rP_0\) 令 \(\lambda=q/(2r)\)。存在不小于 \(1/P(L)\) 的 \(\epsilon_*>0\)，使
\[
   H_*(q)=\left(\frac{S_*-b_*qT}{2}+\epsilon_*q^2\right)_+          \tag{E16}
\]
在该段上递减至零后保持为零。若 \(H_*>0\)，则有 Lipschitz 权 \(a_q\) 满足
\[
 \begin{gathered}
 0\le a_q\le H_*(q),\qquad a_q(\pi,d)=H_*(q),\qquad
                         a_q(2\pi-p,d)=a_q(p,d),\\
       \frac{(\operatorname{lip}a_q)^2}{4c^2 k}\le V_*-q
                                      \quad\text{在 }a_q>0\text{ 上}.
 \end{gathered}                                                     \tag{E17}
\]
局部 Lipschitz 常数按 \((p,d)\) 的欧氏度量取。这是针对每对的条件，后文将沿同一条路径分别积分，不要求各对在同一时刻碰壁。

在 \(p\le\pi\) 考虑参数集
\[
    a,b\in[0,P_0],\qquad
            (r-1)a+2b=(r+1)\lambda,\qquad b\le\frac{2r}{r+1}\lambda .
                                                                    \tag{E18}
\]
它含 \(a=b=\lambda\)。取
\[
 B=2c\min_{a,b}
      \{(r-1)F_a(p)+F_b(p+d)+F_b(p-d)\},\qquad a_q=\min(B,H_*(q)).
                                                                    \tag{E19}
\]
在 \(p=\pi\)，次两项为 \(F_b(2\pi)\)，而 \(F_a(\pi)=F_a(2\pi)/2\)。用 [FIELD (D30)](../small-coulomb81/FIELD.md) 的严格余量得
\[
        B\ge c(r+1)(J_0-\lambda T_0)+q^2/P(L).
\]
这给 (E16) 的壁值和顶端选择。以 \(2\pi-p\) 折回可在另一半使用，势和动能均不变。

## 3　局部斜率

写
\[
     \tfrac12 V_*=(r-1)A+C_++C_-+E,\qquad
       E=D+\tfrac{r-2}4(C_++C_--2A+2D).
\]
有两个下端
\[
             E\ge D,\qquad
             E+C_-\ge \frac{r-1}{r+3}C_+.                         \tag{E20}
\]
第二式逐谐波证明。置 \(X=np/2,\ Y=nd/2\)，令 \(z=\sin(X-Y),\ v=\cos X\sin Y\)。除去共同因子 \(2a_n\)，左边为
\[
      z^2+\{1+(r-2)\cos^2 X\}\sin^2Y
        \ge z^2+(r-1)v^2\ge\frac{r-1}{r+3}(z+2v)^2 .
\]
而 \(z+2v=\sin(X+Y)\)。

取 \(B>0\) 上任一极小参数，记 (E19) 中的固定参数值为 \(B_{a,b}\)，含 \(2c\)。对一列 \(r-1\) 个方向 \((1,0)\) 及 \((1,\pm1)\) 用 Cauchy，得
\[
 \frac{|\nabla B_{a,b}|^2}{8c^2 k}
       \le (r-1)(A-a)_+ +(C_+-b)_++(C_--b)_+ .                    \tag{E21}
\]
实际要留下的是 \(q/2=r\lambda\)。分四种情形。

1. 若 \(A\ge a,\ C_+\ge b\)，从 \(\tfrac12 V_*\) 里扣除 (E21) 右边，至少留下
\[
    (r-1)a+b+E+\min(b,C_-)\ge(r-1)a+b+(b-\lambda)=r\lambda.
\]
因为 \(b-\lambda\le(r-1)b/(2r)\)，且 \((r-1)/(r+3)\ge(r-1)/(2r)\) 由 \(r\ge3\)。

2. 若 \(A<a,\ C_+\ge b\)，则 \(b=2r\lambda/(r+1)\)。事实上第一项在参数略减时仍为零，次两项至少一项正，所以若 \(b\) 还未达上限，可增加 \(b\) 而严格减小目标值。\(b=P_0\) 会使全部原函数为零。又 \(C_-\le A<a\le b\)。用
\(\sqrt{C_+}\le\sqrt A+\sqrt D\) 得 \(A+D\ge C_+/2\)。故扣除 (E21) 后至少剩
\[
    \frac r2(A+D)+\frac{r-2}4 C_+ + b
           \ge\frac{r+1}2 b=r\lambda .
\]

3. 若 \(C_+<b\)，则 \(p+d>\pi\)。否则次两项均为零，略减 \(b\) 后仍为零，可把参数转给正的第一项。在 \(p+d>\pi\) 有 \(p-d\le2\pi-p-d\)，故 \(C_-\le C_+<b\)，两份 \(b\) 的斜率全为零。由 [RANK 第 3 节](RANK.md) 的半角式 \(D+C_+\ge2P_0-A\)。当 \(A\ge a\) 时，(E21) 的左边实际为 \((r-1)^2(A-a)/(r+1)\)，相较右边多留
\(2(r-1)(A-a)/(r+1)\ge A-a\)。所以扣除实际梯度后至少剩
\[
     (r-1)a+2P_0-A+(A-a)
        =r\lambda+2\{P_0-(\lambda+(r-2)b)/(r-1)\}
        \ge r\lambda .
\]

4. 当 \(C_+<b,\ A<a\)，如第二种情形仍有 \(b=2r\lambda/(r+1)\)。全部斜率为零，\(p>\pi/2\) 给 \(A\ge P_0/2\)，所以
\[
      \tfrac12 V_*\ge(r-2)A+2P_0\ge (r+2)P_0/2\ge r\lambda .
\]

最后按 [PRICE 第 3 节](../small-coulomb81/PRICE.md) 对连续参数取极小、截平和折回，即得 (E17)。价格约束 (E18) 使两种梯度的费用在同一壁值下交换。若将 \(V_*\) 写成一份 \(C_2\) 势加一份纯标量势，分别用两种读出时间并取平均，不能由此证明 (E16)。

## 4　一维分量

在 \(D_r\) 的每对用 \(Q_*=2k\)，在两族的中间单项用 \(Q_*=k\)。均取
\[
    V_*=Q_*\Phi(p),\quad S_*=cQ_*J_0,\quad b_*=1,\qquad
      \text{动能}=\tfrac12 c^2 Q_*\dot p^2 .
\]
在 \(0<q\le Q_*P_0\) 上
\(a_q=\min\{H_*(q),cQ_* F_{q/Q_*}(\min(p,2\pi-p))\}\)
就给 (E17) 的一维形式，其中斜率平方的分母为 \(2c^2 Q_*\)，\(H_*\) 按 (E16)。再次使用 (D30) 即可。对所有成对与中间分量，
\[
      \sum_* S_*=c r k J_0,\qquad
      \max_* b_*\le 1+1/r\quad(C_r),\qquad
      \max_* b_*=1\quad(D_r).
\]
