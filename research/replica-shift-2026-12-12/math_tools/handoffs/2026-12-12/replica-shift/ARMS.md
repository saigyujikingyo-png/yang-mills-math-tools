# 两臂同缝的一次计费

在真实闭圆的电缝使用 [FLOW](FLOW.md) 的对齐和同一归一。另在补弧钉一片 \(E\)，使左右臂除缝和该片外互不重叠。相对框采用两端各自的 Haar 变量，左臂读数 \(f\)、右臂读数 \(g\) 可分别含整条本侧路径。给定 \(E,Z=Z_*\)，两臂独立。向量组合可逐实方向处理，复组合用共轭配对。这里平方均含原积分。

## 1　从两份方向词消去漂移

记 \(a=E[f|Z,E], b=E[g|Z,E]\)。电核对 \(Z\) 的导数给
\[
 \nabla a=\beta\,\operatorname{Cov}(X,f|Z,E),\quad
 \nabla b=\beta\,\operatorname{Cov}(X',g|Z,E),\qquad
 M=\operatorname{Cov}(D|Z,E)=\operatorname{Cov}(S|Z,E).
\]
用 \(h(X,Z)-h(X',Z)=v(Z,E)\cdot D\)，其中 \(h\) 取 [BLOCK](BLOCK.md) 的方向词。扣同一条件均值后，与 \(f-g\) 的配对恰为
\(\beta^{-1}E v\cdot\nabla(a+b)\)。
于是
\[
 \boxed{\quad
 \|f-g\|^2
 =\|a-b\|^2+\|f-a\|^2+\|g-b\|^2
 \ \ge\ \|a-b\|^2+\beta^{-2}E|\,(M^\dagger)^{1/2}\nabla(a+b)|^2 .
 \quad}                                                            \tag{32}
\]
只取有限表 \(v\) 时用 \(\beta^{-1}E v^\top\nabla(a+b)\) 和 \(E v^\top M v\) 的完整 Schur 补。差额是两臂中心化之差再扣掉此投影的平方。两臂损失不能与新投影相加。产品读数则有
\(E[(fg-ab)D|Z,E]=(b\nabla a-a\nabla b)/\beta\)，两种导数组合要分清。

若要把 \(v\) 拿回 (30)，不得把另给的 \(E\) 作为免费标签。这里的投影只用于同源损失。只有条件分割确实成立时才能把 \(M\) 的两种读法等同。任意标记的条件律通常不保留这种独立性。

## 2　有符号费用

固定 \(E\)，\(Z\) 的密度记为 \(p\)。对于光滑场，给端点后在 \(\xi\) 上用 Gaussian 分部积分，
\[
 E\,v^\top M v
 =\frac{E|v|^2}{\beta}
 +\frac{E\,{\rm tr}[(\nabla_Z v)^2]}{\beta^2}
 -\frac{E|\operatorname{div} v+v\cdot\nabla_Z\log p|^2}{\beta^2}.     \tag{33}
\]
确实，左侧是 \(v\cdot S\) 对 \(Z,E\) 的条件方差均值，等于
\(v\cdot\xi/\sqrt\beta-\operatorname{div}v/\beta\)
的同一条件方差均值。其二矩由两次分部积分得到，其条件均值由
\(E[\xi|Z,E]=-\nabla\log p/\sqrt\beta\) 给出。中项为带符号的矩阵平方迹，不能改成 Frobenius 平方的等式。对严格三角场中项消失。所有条目通过极化使用相同测度。

## 3　按方向顺序的版本

采用 (30) 的记录，这次策略允许预先读 \(E\)。按 (30) 之后的充分性，完整记录与 \(E\) 给出和 \(Z,E\) 相同的原场条件律。可预测 \(v_i\) 的合成向量 \(A=\sum_i Q_i^{1/2} v_i\)。用 \(S\) 的协方差读 \(M\) 得
\[
 E A^\top M A=E\,\operatorname{Var}(\sum_i v_i\cdot\xi_i\mid E,\text{全记录})
                      \le \sum_i E |v_i|^2 .
\]
这是因为给全记录后 \(\sum_i v_i\cdot z_i\) 已知，而 \(\sum_i v_i\cdot\xi_i\) 是正交增量和。把 \(A\cdot(D-E[D|Z,E])\) 与 \(f-g\) 配对并在可预测表上优化，得
\[
 \sum_i E\big|Q_i^{1/2}E[\beta^{-1}\nabla(a+b)\mid E,z_{<i}]\big|^2
                \le \|f-g\|^2-\|a-b\|^2 .                         \tag{34}
\]
在等分极限，将 (31) 的 \(\mathcal I\) 预算换为 (34) 的右侧，\(D\) 换为 \(\beta^{-1}\nabla(a+b)\)。不再把 (32)、(33)、(34) 的下端叠加。此页可接 [第 58 轮 ARMS](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/1a318cb423730d54f139cc6f4bd90501cbc9c42a/research/grid-innovation-2026-12-12)，前提是分割点、两臂朝向和外部归一完全一致。
