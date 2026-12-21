# 有限真边缘上的半正定证书

本页给 [LAYER (L3)](LAYER.md) 及 [WALL](WALL.md) 的单块格壁版本一个等价的矩阵输入。可以忽略总概率趋零的窗口状态，保留余下状态间的所有相对二次型检验。只涉及同一真实边缘。这里的等价性允许维数随层级增大。

## 1　固定窗的两个有限正矩阵

固定 \(C,w\)，只读该窗格壁记录，词状态 \(a\) 的真实概率 \(p_a\)。先去掉零概率词。所有矩阵可取实对称，因实部与虚部的二次型相加。写 \(P_0=\operatorname{diag}(p_a)\)。取任意正整数 \(q\)。

* 对实向量 \(u=(u_a)\) 令 \(f=u(Z_C)\)，设 \(u^\mathsf{T} A_q u=\|S_q f\|^2\)，\(S_q=q^{-1/2}\sum_{t=0}^{q-1}(-1)^t\tau^tD,\ D=(1-\tau)/2\)。对同一读数由 [COMPARE (K9)](COMPARE.md) 的加权尾有
  \[
       |u^\mathsf{T} A_q u-A_\pi(f)|
                           \le (k_C/q)\,u^\mathsf{T}P_0u.            \tag{C1}
  \]
  在原格有限圆上也有此界，只要求 \(R>4q+8b+16\)。\(b\ge1\) 是含全部读锥余量的时间半宽，可取 \(k_C=100(b+2)^2\)。核对二范数因子时，(10) 本身带 \(\|f\|_2^2\)，有限圆 (6) 的两端平方和是 \(f\) 的反射配对，亦由普通 Cauchy 上控为 \(\|f\|_2^2\)。支架内用相同上端。有了此因子，(C1) 对稀有词也成立。
* 对 [SINGLE (36)](SINGLE.md) 的每个空间位置，取包含参与的交错和及更新块外薄壳的固定有限窗。在该窗内给所有块外记录，计算交错和的条件方差，再对空间位置求和，记作 \(u^\mathsf{T} C_* u\)。这是正半定矩阵，直接由有限窗联合概率计算。由 [WALL §2](WALL.md) 或 [LAYER §2](LAYER.md)，对任一 \(|u_a|\le1\)，
  \[
                  C_{\pi,w}(f)=u^\mathsf{T} C_* u+o_C(1) .         \tag{C2}
  \]
  在此只对**有界**读数声明一致加性误差，未将其改成相对误差。

给定 \(\gamma>0\)，令
\[
           M_q=\gamma(A_q-(k_C/q)P_0)-C_* .
\]
对每个固定 \(C,w,q,\gamma\)，有一个与记录字母数量无关的 \(L<\infty\) 使
\[
              \sum_b |(M_q)_{ab}|\le L p_a .
                                                                    \tag{C3}
\]
事实上每个有序项都是两个格壁词的联合律乘固定标量，一端取指定词的边缘为 \(p_a\)。条件投影项使用同窗内两份给相同外记录的独立样本，两份的边缘仍各为真。对称化取两端平均也保持此界。故可把全部有限标量的绝对值求和作 \(L\)。例如 \(A_q\) 的系数和至多 \(q\)。

## 2　精确等价的半正定检验

原格沿 \(\limsup_R\limsup_N\)，单相层列沿 \(\limsup_m\)。下文用 \(o(1)\) 表示相应趋零，对每个固定 \(C,q\) 分别要求。设 \(\mathcal V_q\) 为以下优化值
\[
 \boxed{\displaystyle
   \mathcal V_q=\min\left\{\sum_a h_a:
                        h_a\ge0,\quad M_q\preceq\operatorname{diag}(h_a)
                  \right\}.}                                      \tag{C4}
\]
则在所选记录上的 [SINGLE (37)](SINGLE.md) 或 [LAYER (L3)](LAYER.md)，等价于
\[
             \mathcal V_q=o(1)
          \quad\text{对每个固定物理窗 } C
                         \text{ 和每个固定 }q\ge1.                  \tag{C5}
\]
若 (C5) 成立，(C1)–(C2) 给有界读数的上确界至多 \(2\gamma k_C/q+o(1)\)。原极限后让 \(q\to\infty\) 即得。反向令
\[
         v_q=\sup_{|u_a|\le1}u^\mathsf{T} M_q u .
\]
由 (C1)–(C2) 和输入，\(v_q=o(1)\) 对每个固定 \(q\) 成立。必须说明从标量到半正定没有留下固定的加性损失。

有限维凸对偶给
\[
       \mathcal V_q=\max\{\operatorname{Tr}(M_q X):
                       X\succeq0,\ X_{aa}\le1\}.
                                                                    \tag{C6}
\]
也可直接说明。对严格正向量 \(b\)，把右边的对角预算改成 \(b\)，所得最大值是有限、单调、正齐次、凹的函数。有限性由 \(|X_{ab}|\le\sqrt{b_ab_b}\) 得到。在全一预算取支撑超平面，斜率 \(h\) 由单调性非负，截距由齐次性为零。任意秩一 \(uu^\mathsf{T}\) 取预算 \(u_a^2+\epsilon\)，令 \(\epsilon\downarrow0\)，得 \(M_q\preceq\operatorname{diag}(h)\)。反方向由取迹即得。

令实高斯向量 \(Y\) 的协方差为任一可行 \(X\)，将每项截断至 \([-T,T]\) 得 \(Y^{(T)}\)。每项方差至多一，故
\[
 \begin{split}
  |E(Y_aY_b-Y_a^{(T)}Y_b^{(T)})|
      &\le 2\,\chi(T),\\
  \chi(T)&=(E[G^2{\bf1}_{|G|>T}])^{1/2}\to0,\qquad G\sim N(0,1).
 \end{split}
\]
由 (C3) 求和，
\[
           v_q\le\mathcal V_q\le T^2v_q+2L\chi(T).
                                                                    \tag{C7}
\]
先取层级极限，再 \(T\to\infty\)，即得 (C5)。这项论证没有使用 \(M_q\) 正半定，也没有把有界读数换成其相对二范数上确界。

## 3　按实际概率删去少量词

同一条件还等价于对每个固定 \(C,q\) 有一组词 \(\mathcal B\)，满足
\[
 \boxed{\qquad
 \sum_{a\in\mathcal B}p_a=o(1),\qquad
 (M_q)_{\mathcal B^c,\mathcal B^c}
                        \preceq \epsilon P_{0,\mathcal B^c},\qquad
                          \epsilon=o(1). \qquad}                   \tag{C8}
\]
\(P_{0,\mathcal B^c}\) 是对角矩阵相同的主子阵。由 (C4) 在 \(\mathcal V_q>0\) 时删去所有 \(h_a>\sqrt{\mathcal V_q}\,p_a\) 的词，总概率至多 \(\sqrt{\mathcal V_q}\)。零值时无需删除。反方向对 \(|u_a|\le1\) 先把坏词处置零，由 (C3) 代价至多 \(2L\sum_{a\in\mathcal B} p_a\)。故 \(v_q=o(1)\)，再用 (C7)。

(C8) 已在余下词的全部方向上作相对比较。坏词集可由同一方窗的完整词决定。只需它在真边缘的总概率消失，**无须**对每种边框逐点证收缩。半正定证书的维数可能很高，本文未给多项式时间算法。只在一张截断表上通过或令 \(\gamma\) 随 \(C\) 趋零均不足以宣称物理隙。
