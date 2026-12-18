# 三个独立的紧 \(U(1)\) 因子再进一阶

取 \(G=U(1)^3,\ \rho=\operatorname{diag}(e^{i\theta_1},e^{i\theta_2},e^{i\theta_3})\)。
原作用是三份相互独立的紧 Wilson 作用，单份参数
\(\lambda=\beta/3,\ \sigma=\lambda^{-1/2}\)。字符
\(\tau=e^{i m\cdot\theta}\) 有 \(C_\tau=3|m|^2\)，\(m\in\mathbb Z^3\) 固定。
取周期均至少 \(32\lceil\beta^2\rceil\)，或先取时间真空。
矩形最大边长 \(1\le R\le C_0\beta\)，\(w\) 为面指示，\(J=d^* w\)，
\(\mathcal E=\langle J,G_4*J\rangle\)。有
\[
 \boxed{\quad -\beta\log W_\tau
       =\frac{C_\tau}{2}\left(1+\frac{3}{4\beta}\right)\mathcal E
             +o(R/\beta).\quad}                                  \tag{57}
\]
误差对给定 \(C_0,m\) 一致。
加法型的非紧高斯 Maxwell 对照取独立颜色，
格曲率协方差是精确二形式投影 \(d d^*\Delta^{-1}\) 乘 \(\sigma^2\)，
则只有 \(C_\tau\mathcal E/2\)，由高斯特征函数直接得到。
所以 (57) 的这个修正单凭紧阿贝尔 Wilson 权就会出现。
没有把它解释为非阿贝尔运行系数。

## 1　标量面与局部替代

只看一份因子。取圆上的光滑奇函数 \(b(\theta)\)，在 \(|\theta|\le\pi/3\)
等于主值 \(\theta\)，在 \(\pi\) 附近截为零。
设 \(B_p=b(\theta_p)/\sigma,\ \varphi_p=B_p-\sin(\theta_p)/\sigma\)，
\(\theta_p\) 为有向面角。对每个固定 \(q<\infty\)，
\[
 \|B_p\|_q\le C_q,\quad \|dB\|_{L^q\ {\rm 每胞}}\le C_q e^{-c_q\beta},
 \quad \varphi_p=\sigma^2 B_p^3/6-\sigma^4 B_p^5/120
                                  +O_{L^q}(\sigma^6).              \tag{58}
\]
由 [原面联合矩](../../2026-12-12/variance69/TRANSFER.md)，
单面超出固定小球的概率指数小。六面全在 \(|\theta|<\pi/4\) 时，
三胞的带向主值和是 \(2\pi\) 的整数倍，模长又小于 \(2\pi\)，故为零。
截断一阶导数同样只在指数小的集合偏离一。

令 \(M=\lceil\beta^2\rceil,\ P=d d^*g_M*\)，\(g_M\) 取
[BILINEAR (27)](BILINEAR.md) 的平滑截断。它是自伴卷积算子，
在本页只作有限支撑试场。沿各方向一共有限个取向。
\[
 P_{pp}=1/2,\quad
 \sup_p\sum_q|P_{pq}|\le C\log(2M)=:L_0,\quad
 \sup_{p,q}|P_{pq}|\le C .                                       \tag{59}
\]
对角用 \(g_M=G_4\) 于原点附近，四轴对称，每个取向取两根轴的二差。
行和用距离负四次方。记 \(c=Pw\)，则
\[
 \langle w,c\rangle=\mathcal E,\quad
 \|c\|_2^2=\mathcal E+O((R/M)^3)\le C R,\quad
 \|c\|_1\le C R^2 L_0,\quad \|c\|_\infty\le C .                    \tag{60}
\]
前两式沿 [RECTANGLE (37)](RECTANGLE.md) 的自由核估计，
最后一式在二维平面求距离负四次方的和。
这里所有邻域均嵌入原格，也可在周期格上作同一个自伴截断卷积。

记 \(\widetilde P=P+r_M*\)，其中 \(r_M=\delta_0-\Delta g_M\)，
光滑截断取偶函数，故两表均自伴。
\(\widetilde P\) 同样有 (59) 的绝对值上端，放宽 \(L_0\) 的常数即可。
写 \(\widetilde c=\widetilde P w\)。有
\[
 \|\widetilde c-c\|_2\le C R^2/M^2,\qquad
 \|\widetilde c\|_1\le C R^2 L_0 .
\]
对固定实 \(t\) 在有界区间内，记
\(D=\exp(it\sigma\langle w,B\rangle),\ \psi=ED\)。
取 \(H\) 为至多四个 \(B_j\) 的乘积，允许重复和空积，\(\partial_j H\)
为形式偏导。则
\[
 E B_p H D=\sum_j P_{pj}E[(\partial_j H)D]
              +it\sigma c_p E[H D]+\sum_j \widetilde P_{pj}E[\varphi_j H D]
              +O(\sigma^8).                                      \tag{61}
\]
先用 (32) 和 (58) 逐面写成
\[
 B= P(\sin\theta/\sigma)+\widetilde P\varphi+
             r_M*(\sin\theta/\sigma)+O_{L^q}(M e^{-c_q\beta}).
\]
只给**正弦**的平滑平均用 [FOREST (5)](FOREST.md)，
它的 \(L^2\) 上端为 \(C\|r_M\|_2\le C M^{-2}=O(\sigma^8)\)。
用 (5) 的阿贝尔版本，没有第二项和 \(H^3\) 限制。
本页的 \(O(M)\) 盒嵌入原格，所用时间段不到半圈。
阿贝尔伴随恒等，故没有换路损失。
第一项是在原边以 \(\sigma d^*(g_M*\delta_p)\) 作速度的精确得分。
分部积分，\(b'\) 偏离一的部分由 (58) 后的尾界支付。
所有被测支持及系数和仅多项式增长，得到 (61)。
若把第三项直接换成 \(r_M*B\) 后套用 (5)，就会漏计 \(\widetilde P-P\)。

## 2　两次代回奇矩

以下所有期望都带同一 \(D\)。记 \(m_{k,p}=E(B_p^kD)\)。
从 (61) 对 \(1,3,5\) 个面变量归纳，任意这些奇数长度的乘积满足
\[
 |E B_{p_1}\cdots B_{p_j}D|
       \le C\left(\sigma\sum_i |c_{p_i}|+\sigma^2 L_0\right).       \tag{62}
\]
每个收缩配掉两个变量，带 \(c\) 的项用剩下乘积的普通矩，
末项用 (58) 的 \(O(\sigma^2)\) 及行和。
于是 \(m_{2,p}=P_{pp}\psi+O(\sigma^2 L_0)\)，
因为剩余一次项是 \(it\sigma c_p m_{1,p}\)。

再对 \(H=1,B_p^2\) 使用 (61)，把 \(\varphi_j\) 的三次项代回 (62)，
其余五次以上先按绝对值 \(O(\sigma^4)\) 计。
设 \(A_p=\sum_j|\widetilde P_{pj}||c_j|\)，得
\[
 \begin{split}
 m_{1,p}&=it\sigma c_p\psi+
                  O(\sigma^3 A_p+\sigma^4 L_0^2),\\
 m_{3,p}&=3it\sigma P_{pp}c_p\psi+
       O\big(\sigma^3(A_p+L_0|c_p|)+\sigma^4 L_0^2\big).
 \end{split}                                                       \tag{63}
\]
第二行主项为 \(2P_{pp}m_{1,p}+it\sigma c_p m_{2,p}\)。
用 (58)、(62) 的第五矩及 (63) 得
\[
 E\varphi_p D=\tfrac12 it\sigma^3 P_{pp}c_p\psi
      +O\big(\sigma^5(A_p+L_0|c_p|)+\sigma^6 L_0^2\big).             \tag{64}
\]
这是对实际紧群权的估计。没有把奇矩逐点当成零。

## 3　特征函数与误差

对 \(\psi\) 求导，先用 (61) 的 \(H=1\)，再代入 (64)，得到
\[
 \psi'=-t\sigma^2\mathcal E\,\psi+
           i\sigma\sum_p\widetilde c_p E\varphi_p D+O(\sigma^9R^2)
      =-t\sigma^2(1+\sigma^2/4)\mathcal E\,\psi+
          O(\sigma^6 L_0 R+\sigma^7 L_0^3 R^2).                    \tag{65}
\]
这里用了 \(\|A\|_2\le L_0\|c\|_2\) 及
\(\langle\widetilde c,c\rangle=\mathcal E+O((R/M)^3+R^{5/2}/M^2)\)。
误差与 \(\sigma^4 R\) 的比至多 \(C(\sigma^2 L_0+\sigma^3 R L_0^3)=o(1)\)。
因 \(\sigma^2\mathcal E\) 有界，从 \(\psi(0)=1\) 解到任一固定整数 \(t\)
得到
\[
 -\log\psi(t)=\tfrac12 t^2\sigma^2(1+\sigma^2/4)\mathcal E
                                             +o(\sigma^4R).
\]
反演对称使 \(\psi\) 为实，首项指数在固定区间有正下端。
截断角的指数与真正整环字符仅在矩形内某面离开小球时可能不同，
其概率 \(O(R^2e^{-c\beta})\)。三个独立因子分别取 \(t=m_i\) 相乘即得 (57)。

