# 归一热核行给出全部非零整动量的上端

采用[共同运行及实谱表](../../2026-12-13/physical-seed89/SOURCES.md)。\(K(t)\) 是某一固定空间首值归一的普通热迹。保留整数标记，写
\[
       M(t)=\sum_{\mathbf n_i\ne0} e^{-t E_i}.
\]
不要求横截面有任何对称性。这里 \(\mathbf n_i\) 可以取一根或全部三根整动量，余者不投影。任意实 \(t>0\) 有
\[
 \boxed{\quad K(t)-\Re K_{\theta}(t)\le C[K(t)-K(2t)],\qquad
              M(t)\le C[K(t)-K(2t)],\qquad C<15 .\quad}           \tag{3}
\]
\(\theta\) 是任意平移，缝迹用**同一首根**。还可将右端换成
\(Ct\sum E_i e^{-t E_i}\)。其中 \(K(t)\) 和 \(K(2t)\) 的差保留绝对重数，没有把相对差当成绝对误差。这里不限制差的大小。

## 1　有限格逐行

先取同一有限格上的真空归一正转移整步 \(P\)，平移可取任一有限群作用，要求保持底测度且与 \(P\) 交换。用偶数步，令 \(a_x\) 为 \(P^{1/2}\) 的核行，\(e_x=a_x/\|a_x\|\)，
\(d\mu(x)=\|a_x\|^2dx\)。\(dx\) 是原空间底测度，零行删去。
\[
 \mu(1)=\operatorname{Tr}P,\quad \int e_x\otimes e_x\,d\mu=P,\qquad
 z(x,y)=\langle e_x,e_y\rangle\in[0,1].
\]
最后一个正号来自 \(P\) 的非负核。对任一平移 \(g\) 有 \(e_{gx}=U_ge_x\)。记
\[
 A(x)=1-\int z(x,y)^2\,d\mu(y),\qquad
 B(x)=\int z(x,y)(1-z(x,y))\,d\mu(y).
\]
两者非负、平移不变，且
\[
 \int A\,d\mu=D=\operatorname{Tr}(P-P^2),\qquad
 \int B\,d\mu\le D .
\]
第一式用 \(A=\langle e_x,(1-P)e_x\rangle\)。第二式用
\(\iint z\,d\mu d\mu=\langle \|a_\cdot\|,P\|a_\cdot\|\rangle\le\operatorname{Tr}P\)。

写 \(r=z(x,gx), z=z(x,y), w=z(gx,y)\)。由 \(z+w\le\sqrt{2(1+r)}\)，有
\[
 z(1-z)+w(1-w)\ge 2c(r)zw,\qquad c(r)=\sqrt{2/(1+r)}-1 .
\]
记 \(s=z+w\)。若 \(s\le1\)，左端至少为 \(2zw\)。若 \(s>1\)，三根单位向量的 Gram 约束给 \(2(1+r)zw\ge s^2-1+r^2\)。故左端除以 \(2zw\) 至少为 \(1-(1+r)(s^2-s)/(s^2-1+r^2)\)。这个函数关于 \(s\) 非增，因 \(s^2-(2s-1)(1-r^2)\ge0\)。在上端 \(s=\sqrt{2(1+r)}\) 恰取 \(c(r)\)。又
\(\int zw\,d\mu=\langle e_x,P e_{gx}\rangle\ge r-A(x)\)，因为 \(I-P\ge0\) 且平移不变。故
\[
                  B(x)\ge c(r)[r-A(x)].                            \tag{4}
\]

取固定 \(r_0\in(0,1)\)。在有限平移路径 \(g_0=1,\ldots,g_l=g\) 上，令
\(h_x=\max_j\|e_{g_jx}-e_{g_{j-1}x}\|\)。若 \(r<r_0\)，在第一处下穿把 (4) 用于 \(r'\in[r_0-h_x,r_0]\)，得
\(r_0\le A+B/c(r_0)+h_x\)。若 \(r\ge r_0\)，由
\[
    \frac{r c(r)}{1-r}
       =\frac{r}{\sqrt{1+r}(\sqrt2+\sqrt{1+r})}
\]
非减及 \(c(r)\le c(r_0)\)，同样有
\[
       r_0(1-r)\le A+B/c(r_0)+h_x .                               \tag{5}
\]
这里可在后一种情形把左端再除以 \(1-r_0\)。端点 \(r=1\) 直接成立。

## 2　沿可细分的真缝取限

任意固定有理 \(\theta\)，取从零到它的 \(l\) 个相同步长 \(\theta/l\)，使用原提取上可共同对齐的有限平移群。此时 \(h_x\) 恒取首步的值，
\(\int h_x^2d\mu=2(\operatorname{Tr}P-\Re\operatorname{Tr}PU_{\theta/l})\)。
先固定 \(l\)、形状及时长，按原限序读 (5) 的积分。左侧为
\(r_0[K(t)-\Re K_\theta(t)]\)，末项至多
\[
              \sqrt{2 K(t)[K(t)-\Re K_{\theta/l}(t)]}.
\]
由[第 87 轮整数标记 (6)](../../2026-12-13/physical-shift87/INTEGER.md) 和绝对可和，令 \(l\to\infty\) 后末项消失。没有在单张固定格上把离散平移认作连续路径。连续延拓并在实角上按 Haar 积分给第二式。取 \(r_0=12/25\)，
\[
   C=\frac{1+1/c(r_0)}{r_0}
     =\frac{1}{r_0(1-\sqrt{(1+r_0)/2})}<15,
\]
最后一步是 \(37/50<(31/36)^2\)。

这个方法也适用于共轭通道等任意有可细分对称的保正核，只要有同一有限根归一及上述平移取限。有限循环群自己没有这种结论。取一个固定的有限循环群，转移以趋一概率完全不动，余时均匀化，\(D\to0\) 而 \(M\) 趋向群阶减一。
