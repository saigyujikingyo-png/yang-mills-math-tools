# 任意紧简单群在高慢能级上的逐轴下端

本页用 [DIRECTION §1](../small-coulomb75/DIRECTION.md) 的局部伸缩思路，给任意紧简单李代数一条随能量增长的下端。无需低谱的数值输入，也不要求空间盒接近立方。

## 1　结论与适用范围

取 [LOCAL (1184)](LOCAL.md) 的齐次矩阵 Hamilton 量，写
\[
 C=C_{\rm Ad},\quad
 \operatorname{Tr}(\operatorname{ad}_x^*\operatorname{ad}_x)=C|x|^2,
 \qquad
 \gamma=\max_{|x|=|y|=1}|[x,y]| .
\]
取更大的 \(\gamma\) 也成立，例如可取 \(\sqrt C\)。对每个本征能 \(E\) 和每一轴有
\[
 \boxed{\quad [K_i]_E\succeq q_*(E) I_E,\qquad
   q_*(E)=\frac{4E/5}{3+8\gamma E/(C R_E)},\qquad
   R_E=\left(\frac{5^{3/2} E}{6\gamma^2}\right)^{1/4} .\quad}
                                                                    \tag{1212}
\]
本页 \(R_E\) 是半径。\(q_*(E)\) 严格增大且按 \(E^{1/4}\) 发散。这一证明对整个慢空间和颜色单态限制都成立。由伸缩及旋转，真空 \([K_i]_{E_0}=2E_0/9\)。还可用不变试态 \(\exp(-\omega|x|^2/2)\) 得
\[
 E_0\le \min_{\omega>0}\left(\tfrac34d\omega+
                \tfrac{3 C d}{8\omega^2}\right)
      =\tfrac98 d C^{1/3}.
\]
因此 \(q_*(E)\le d C^{1/3}/4\) 已给足够的有限例外范围。只需对这个范围内的激发另作低簇研究。此处没有给出整个范围内的额外正性结论。

## 2　法向振子与径向伸缩

固定 \(i\)，令 \(z=x_i,\ Y=(x_j,x_k),\ D=2d,\ r=|Y|\)。写
\[
  U=\tfrac12\sum_{a=j,k}|[z,x_a]|^2,\qquad
  W=\tfrac12|[x_j,x_k]|^2\le\gamma^2 r^4/8 .
\]
对任一归一本征态记期望为尖括号。伸缩 \(z\) 给 \(q=\langle K_i\rangle=\langle U\rangle\)。给定 \(Y\)，令 \(M_Y=\sum_{a=j,k}\operatorname{ad}_{x_a}^*\operatorname{ad}_{x_a}\)。完成一维振子平方，允许零频，得到
\[
 K_i+U\succeq\tfrac12\operatorname{Tr}M_Y^{1/2}
       \ge \frac{C}{2\gamma}\,r,\qquad
                    \langle r\rangle\le\frac{4\gamma}C q .
                                                                    \tag{1213}
\]
中间用 \(\|M_Y\|\le\gamma^2 r^2,\ \operatorname{Tr}M_Y=C r^2\)，在 \(r=0\) 连续取零。

对光滑实权 \(f(r)\) 置 \(\chi=f+rf'\)。以向量场 \(fY\) 和一半散度组成的反对称微分算子与 \(H\) 求交换子，再以 \(\chi\bar\psi\) 测试本征式取实部，分别有
\[
 \begin{split}
  \int\chi|\nabla_Y\psi|^2+
       \int\frac{f-\chi}{r^2}|\nabla_S\psi|^2
         -\tfrac14\langle\Delta_Y((D-1)f+\chi)\rangle
      &=\langle f(2U+4W)\rangle,\\
 E\langle\chi\rangle
      &=\tfrac12\int\chi|\nabla_Y\psi|^2
       -\tfrac14\langle\Delta_Y\chi\rangle
       +\langle\chi(K_i+U+W)\rangle .
 \end{split}
\]
这里 \(\nabla_S\) 是单位球角梯度。第一式用 \(fY\) 的对称导数在径向、角向分别为 \(\chi,f\)。下文权函数关于 \(r^2\) 光滑，全部积分可由 [REDUCE §2](../spatial-shape72/REDUCE.md) 的 Schwartz 正则性直接分部。消去径向导数得到
\[
 \begin{split}
 E\langle\chi\rangle
     ={}&\big\langle \chi K_i+(f+\chi)U+(2f+\chi)W\big\rangle\\
        &+\tfrac18\langle\Delta_Y((D-1)f-\chi)\rangle
          -\tfrac12\int\frac{f-\chi}{r^2}|\nabla_S\psi|^2 .
 \end{split}                                                       \tag{1214}
\]

## 3　一个有符号的径向权

取任意半径 \(R>0,\ t=r/R,\ f=(1+t^2)^{-3/2}\)。于是
\[
   \chi=\frac{1-2t^2}{(1+t^2)^{5/2}},\qquad
   2f+\chi=3(1+t^2)^{-5/2},\qquad f-\chi\ge0 .
\]
有 \(\chi\le1,\ f+\chi\le2,\ 1-\chi\le 2t\)。最后一式由
\(|df/dt|=3t/(1+t^2)^{5/2}\le1\) 及
\(1-\chi=1-f-t\,df/dt\) 得出。尤其 \(\chi\) 不必处处非负。关键是
\[
 \begin{split}
 -\frac{R^2}3(1+t^2)^{9/2}\Delta_Y((D-1)f-\chi)
     ={}&D(D-4)+(2D^2-8D+30)t^2\\
         &+(D+1)(D-5)t^4 \ \ge 0 .
 \end{split}                                                       \tag{1215}
\]
为核对，\((D-1)f-\chi=(D+1)f-3(1+t^2)^{-5/2}\)，且
\(R^2\Delta_Y(1+t^2)^{-a}=-2a[D+(D-2a-2)t^2]\,(1+t^2)^{-a-2}\)。非阿贝尔简单性确保 \(D\ge6\)。

由 \(t^4/(1+t^2)^{5/2}\le16/5^{5/2}\)，用 (1213)–(1215) 得
\[
    E\left(1-\frac{8\gamma q}{C R}\right)
     \le E\langle\chi\rangle
     \le 3q+\frac{6\gamma^2}{5^{5/2}}R^4 .
                                                                    \tag{1216}
\]
这里 \(\chi\) 与 \(K_i\) 对易，故 \(\langle\chi K_i\rangle\le q\)。取 \(R=R_E\) 使最后一项等于 \(E/5\)，即得 (1212)。该估计对簇内每一个归一向量成立，因此直接给出矩阵序。

## 4　低簇上统一矩阵判据的必要性

对给定正慢簇 \(E>E_0\)，下列两项等价。

1. 每个 \(i\) 上 \([K_i]_E\succeq(2E_0/9) I_E\)。
2. 对所有空间周期和所有整数 \(r\ge1\)，[RECT (1205)](RECT.md) 的 \(B_E-B_{E_0} I_E\) 正定。

第一项推出第二项由 \(\lambda_i>0\) 和
\(\sum_i([K_i]_E-(2E_0/9)I_E)=(2/3)(E-E_0)I_E\)。
反之选第 \(i\) 轴为唯一最长轴的固定矩形盒。由 (1204)，\(e_i\) 严格最大，且每个 \(u_a<e_i\)。于是
\(B_E/e_i^r\to[K_i]_E\) 和 \(B_{E_0}/e_i^r\to 2E_0/9\)，取极限给第一项。这只是在比较一族有限矩阵，没有让真实谱展开的阶数随耦合增长。

故对一个给定简单李代数，要求整个矩阵严格正的普遍判据只剩有限多个固定的慢问题。若某个方向矩阵失去半正性，不能立即推断真实的有序分支出现反号，还需检查 [BLOCK (1203)](BLOCK.md) 的旧分裂。
