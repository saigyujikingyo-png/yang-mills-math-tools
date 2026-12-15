# 每条短段都能按本身热迹的一次倒数回收吗

设 \(t_d\) 为 [SHORTER](SHORTER.md) 的**精确**两票热浴期望。
下面的有限格反例在 \(s=6d\) 有
\[
         K(s)\longrightarrow1,\qquad K(d)\to\infty,\qquad
         t_d\asymp K(d)^{-4/3}.                                     \tag{65}
\]
因此只靠正转移和组成幂，不能把 (63) 下端一律改成 \(c/K(d)\)，
甚至不允许用固定的 \(c/K(d)^\alpha\) 且 \(\alpha<4/3\)。
取 \(d\) 为一格。只要求正整数时间的正核，
没有声称这些矩阵在任意实分数步上都有逐点非负核，也没有构造 Wilson 理论。

## 1　稀疏的正转移

取素数幂 \(q\) 的射影平面，\(N=q^2+q+1\) 个齐次点。
以任一非退化对称双线性型 \(b\) 令 \(X_{ij}=\mathbf1_{\{b(i,j)=0\}}\)，容许自圈。
每个正交平面给 \(q+1\) 个点，两个不同平面交在唯一一点。故 \(X\) 对称且
\[
       X^2=q I+\mathbf1\mathbf1^*,\quad
       D=\frac{X+\sqrt q I}{q+1+\sqrt q},\quad
       D\mathbf1=\mathbf1,\qquad D\succeq0 .
\]
在常数的正交补上 \(D\) 的谱包含于 \(\{0,2\sqrt q/(q+1+\sqrt q)\}\)。
取 \(\epsilon=N^{-2},\ T=(1-2\epsilon)D+\epsilon I+\epsilon\mathbf1\mathbf1^*/N\)。
各项及全部谱严格正，首根为一，\(K(d)=\operatorname{Tr}T\asymp q^{3/2}\)，
后者用 \(0\le\operatorname{tr}X\le N\) 即够。
又 \(K(6d)\le1+(N-1)(2/\sqrt q+\epsilon)^6=1+O(q^{-1})\)，
\((T^5)_{ij}=1/N+O(q^{-5/2})\) 一致成立。

## 2　四条边全部要能接上

记 \(a=T_{xy}T_{uv}, b'=T_{xv}T_{uy}\)，则
\[
        K(6d)^2 t_d=\sum_{x,y,u,v}
             (T^5)_{xy}(T^5)_{uv}\frac{a b'}{a+b'} .
\]
因 \(ab'/(a+b')\ge \min(a,b')/2\)，只取 \(x=u\) 后得到
\(t_d\ge1/(2N)\)，直接对真实起始边缘用 Cauchy 即可。

反向只要证明 \(\sum\min(a,b')=O(N)\)。
把 \(T\) 改回 \(D\) 在此和式上至多多付 \(16\epsilon N^2\)，
因为每行的一次距离至多 \(4\epsilon\)，分别对两份二重积望远。
在 \(x=u\) 或 \(y=v\) 处以行和、列和至多付 \(2N\)。
若 \(x\ne u,y\ne v\)，\(y,v\) 必须同时在 \(x,u\) 的支持交内。
给支持增补本点之前该交只有一元，之后至多三元。
若增补带来了新交点，则 \(X_{xu}=1\)，故这样的有序四元组至多 \(6N(q+1)\) 个。
两个方向中必有一个完全不使用对角，因为四个位置上的对角元互不同行列。
所以每项至多 \(1/(q+1+\sqrt q)^2\)。合并即得 (65)。

检验用的 [plane.py](plane.py) 在特征二的平方阶有限域上直接枚举支持。
这项反例也说明第 2 节固定 \(d\) 与 [SHORTER 第 3 节](SHORTER.md) 允许把
积分厚度成倍增长是不同的量词。
