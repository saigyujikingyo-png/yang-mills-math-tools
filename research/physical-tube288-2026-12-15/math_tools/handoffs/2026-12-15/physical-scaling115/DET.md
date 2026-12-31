# 用一个正二次型核对第 114 轮的算术障碍

这是 [E16–E20](../physical-energy114/README.md) 的独立末段。只需要固定维数中的二阶上界和有界角色的极限。可直接从 E16、E18、E19 进入，省去构造两次无限序列弱极限。全篇用自然对数，\(\mathbb T\) 取长度一。

## 1　带容差的有限判据

设 \(Z\in\mathbb R^n\) 是任意实随机向量，任给实正定矩阵 \(B\)。记
\[
 r_Z(k)=\mathbb E e^{2\pi i k^{\mathsf T}Z},\qquad
 \xi_Z(B)=\sum_{k\in\mathbb Z^n\setminus\{0\}}
       e^{-\pi k^{\mathsf T}B^{-1}k}|r_Z(k)|.
\]
则
\[
 \boxed{\qquad
 \log\det B\ \le\ 2\pi\mathbb E Z^{\mathsf T}BZ+
                          2\log(1+\xi_Z(B)).\qquad}                \tag{F1}
\]
对左侧同时保留整个相关矩阵。证明是
\[
 e^{-\pi\mathbb E Z^{\mathsf T}BZ}
 \le\mathbb E e^{-\pi Z^{\mathsf T}BZ}
 \le\mathbb E\sum_{j\in\mathbb Z^n}e^{-\pi(Z-j)^{\mathsf T}B(Z-j)}
 \le (\det B)^{-1/2}(1+\xi_Z(B)).
\]
第二项的周期化在基本盒上一致收敛。按整数单元展开各 Fourier 系数，正交对角化后由一维高斯积分即得末式。对实频率 \(s\) 的一维变换也可直接分部积分解 \(u'(s)=-2\pi s u(s),\ u(0)=1\)。因 \(B^{-1}\) 正定，傅里叶级数绝对一致收敛。若只知 \(|k|_\infty\le L\) 内的有界角色，令 \(a=\pi/\|B\|_{\rm op}\)，则未算的尾在 \(\xi\) 中至多
\[
 2n(1+\sqrt{\pi/a})^{n-1}
     \frac{e^{-a(L+1)^2}}{1-e^{-a(2L+3)}}.                       \tag{F2}
\]
这是对超出的一坐标求并，单尾按连续两项之比放大为几何级数，其余坐标以单调积分估计。

若取模一的分布是 Haar，\(\xi_Z(B)=0\)。更一般地，若该分布与 Haar 的 KL 费用不超过 \(h\)，F1 的 \(2\log(1+\xi)\) 可换成 \(2h\)。令 \(D(z)\) 为上述周期化乘 \(\sqrt{\det B}\)，这是圆环概率密度。用 KL 非负性得 \(h\ge\mathbb E\log D(Z)\ge(\log\det B)/2-\pi\mathbb E Z^{\mathsf T}BZ\)。两种误差可取小。

## 2　直接传给原整数窗

取 [E15](../physical-energy114/README.md) 的 \(Z=(Y_0,\ldots,Y_{n-1})\)。以 \(\Lambda\) 为 E16 的同一个上界测度，对实系数可先将它与反射平均。置
\[
 T_n(\Lambda)_{jk}=\int_{\mathbb T}\cos(2\pi(j-k)\theta)\,d\Lambda(\theta).
\]
先固定 \(n,B\)，按 E16 对 \(B^{1/2}\) 的每一行使用上端相加。按 E18 先送 \(J\) 后送 \(H\) 到无穷，E19 使任一非零整数角色都消失。F2 允许先截有限组角色。于是
\[
 \log\det B\le 2\pi\operatorname{tr}(BT_n(\Lambda)),\qquad
 \boxed{\quad\det T_n(\Lambda)\ \ge\ (2\pi e)^{-n}.\quad}          \tag{F3}
\]
第二式取 \(B=(2\pi)^{-1}(T_n(\Lambda)+\delta I)^{-1}\)，右端至多 \(n\)，最后送 \(\delta\downarrow0\)。无需在极限上预先知道有密度，更不需要协方差收敛成等号。若只对固定有限块取得不超过 \(h_n\) 的上述费用，则右边下端再乘 \(e^{-2h_n}\)。

## 3　对绝对连续部分的必要条件

写反射平均后的测度为 \(\Lambda=w\,d\theta+\Lambda_\perp\)。即使每个 \(n\) 允许在 F3 第一式右边加 \(2h_n\)，若 \(\liminf h_n/n=h<\infty\)，也必有
\[
 \boxed{\qquad
       \int_{\mathbb T}\log(2\pi e\,w(\theta))\,d\theta\ge-2h .
 \qquad}                                                         \tag{F4}
\]
特别地 \(w>0\) 几乎处处。这里只需一个正三角多项式。任取连续、偶、严格正的 \(f\)，置 \(B=T_n(f\,d\theta)\)。以一组正交归一的实本征向量 \(u_j\) 写 \(P_j(\theta)=\sum_k u_{jk} e^{2\pi i k\theta}\)，则 \(\int|P_j|^2=1,\ \sum_j|P_j|^2=n\)。对每个本征值 \(\int f|P_j|^2\) 用对数凹性，
\[
 n^{-1}\log\det B\ge \int\log f,\qquad
 n^{-1}\operatorname{tr}(BT_n(\Lambda))=\int (f*\mathcal K_n)\,d\Lambda ,
\]
其中 \(\mathcal K_n(\theta)=n^{-1}|\sum_{k=0}^{n-1}e^{2\pi i k\theta}|^2\)。它积分一，在任意零邻域外为 \(O(1/n)\)，故卷积一致趋 \(f\)。沿实现下极限的子列得
\[
                    \int\log f-2\pi\int f\,d\Lambda\le2h.         \tag{F5}
\]
可先只在严格正三角多项式上取 \(f\)，再以上述卷积逼近连续函数。

固定 \(M>1\)，将 \(f\) 限在 \([1/M,M]\)。用有限测度 \(d\theta+d\Lambda\) 的正则性逼近简单函数，再截到该区间并与反射平均，可取有界可测偶函数。对携带 \(\Lambda_\perp\) 的对称零测集取 \(f=1/M\)，其余取 \(1/(2\pi w)\) 截到该区间，\(w=0\) 时取上端。此时 \(\log f-2\pi fw\) 随 \(M\) 非减，且由 \(-2\pi w\) 下控。用单调收敛和 \(\Lambda_\perp(\mathbb T)/M\to0\) 即得 F4。

在 E13 已知 \(\Lambda\) 奇异时，甚至无须 F4 的完整取极值。取非负连续偶函数，在携带任意高比例质量的紧零测集上等于一个很小正数，在其小邻域外等于一个很大常数。先定后者，再定前者和漏量，最后缩邻域，就能让 F5 左端超过任意固定数。因此 E16、E18、E19 在 \(D>0\) 下不相容。

这里的 \(1/(2\pi e)\) 是对数平均的界，不代替有限维覆盖可给出的均方常数 \(1/12\)。不只检查一个整数向量。实际用到同一个正二次型，但要控制其全部整数谐波或 F2 的有限截断。单一整数向量的一个特征函数值不蕴含联合均匀。
