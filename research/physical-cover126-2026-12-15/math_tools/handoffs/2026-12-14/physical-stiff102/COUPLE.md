# 真实时间层与一份高斯边噪声同时耦合

沿用 [WORK](WORK.md)，\(\epsilon=\beta^{-1/2}\)。
所有群上同时采用同一忠实表示定义的李度量。写 \(d=d_X\)，
\((df)_{xy}=f_x-\mathrm{Ad}_{X_e}f_y,\quad H=d^*d\)。
记 \(a_e=\nabla^L\phi(P_e)\)，\(S=\epsilon^{-1}d^*a\)，
本页 \(S\) 含归一化。给定 \(X,Y\)，无需任何背景接近平坦的条件。
存在一个联合抽法使 \(q\) 服从原条件律，\(z\) 服从独立标准李代数边高斯，
且同时对任意只读 \(X,Y\) 的线性映射 \(B\) 和 \(p\ge2\)，
\[
 E_*\|B(S-d^*z)\|^p
 \le E_* E_\xi \|B(d^*-D(q)^*)\xi\|^p ,
 \qquad D(q)f=\partial_f a .                                        \tag{7}
\]
\(\xi\) 为右侧另抽的标准边高斯。该构造保持整张联合表，这给二次型的半正定序，允许先取任意线性组合再估算。交叉误差可用 Cauchy，不声称逐个非对角元有序。
一根边对 \(D(q)\) 的贡献与 \(d\) 的差逐场至多
\[
 |((D-d)f)_e|\le C |1-P_e|(|f_x|+|f_y|).
\]
这是把 \(\rho(P_e)\) 沿 \(e^{u f_x}P_e e^{-u\mathrm{Ad}_{X_e}f_y}\) 求导，
在单位元处恰为 \(df\)。因此若 \(B\) 是确定的，或其按顶点分块的
列范数有只依赖格子尺寸的确定上端 \(b_x\)，则
\[
 \big(E\|B(S-d^*z)\|^p\big)^{1/p}
       \le C_p\epsilon\big(\textstyle\sum b_x^2\big)^{1/2}.          \tag{8}
\]
范数上端可取各列块的 Hilbert–Schmidt 范数。
这里先对高斯用二次型矩估计，再用真单面 \(p\) 阶矩与 Minkowski。
(7) 本身也适用于二维或其他维数的电层。(8) 的外层期望使用 Wilson 分布。

## 1　一次沿全部边插值

下面的 \(q,\xi\) 暂时相互独立，令
\[
 X_\theta=\cos\theta\, S(q)+\sin\theta\,d^*\xi,\qquad
               0\le\theta\le\pi/2 .
\]
测试 \(F\) 取光滑紧支撑标量。因
\(\partial_f\sum_e\phi(P_e)=\langle a,df\rangle\)，
左 Haar 分部积分给
\[
 E_*[\langle f,S\rangle F(X_\theta)]
       =\cos\theta\, E_*\langle d^*D(q)f,\nabla F(X_\theta)\rangle .
\]
右侧对 \(\xi\) 分部，故
\[
 E_*[\dot X_\theta\mid X_\theta=x]=v_\theta(x)
 =\cos\theta\,E_*[(d^*-D(q)^*)\xi\mid X_\theta=x].                    \tag{9}
\]
两个条件期望都还给着 \(X,Y\)。本式保留一次有序导数，不能直接代入
对称 Hessian。由左端，速度在 \(E=\operatorname{ran}d^*\) 内。

在 \(E\) 上 \(H\) 正定。若 \(E=0\) 即为平凡情形。
\(\theta>0\) 时密度是紧支撑律和 \(H\sin^2\theta\) 高斯的卷积，光滑严格正。
给 \(q,X_\theta=x\) 后 \(\xi\) 的均值为
\(dH^\dagger(x-\cos\theta\,S(q))/\sin\theta\)。故速度在每个
\([\delta,\pi/2]\) 上局部光滑且至多线性增长。增长常数只用于固定两片的存在性。
由普通微分方程，从 \(\pi/2\) 的 \(d^*z\) 沿此速度反向积分。
任意 \(\theta\ge\delta>0\) 所得边缘即 \(X_\theta\) 的律，因为后者由 (9)
满足连续方程，用逆流拉回测试即恒定。未主张 \(X_\theta\) 原来的逐样本路径沿此流走。

对新路径速度积分。对 \(B\) 乘后的速度先给定 \(X_\theta\) 作 Jensen，
再用总质量为一的 \(\cos\theta\,d\theta\) 作 Jensen。
先取 \(B=I\) 可得反向路径到零时几乎处处有极限，且极限律为 \(S\)。
然后给终值按 \(S(q)\) 的真实条件纤维抽 \(q\)，对任何 \(B\) 同时得 (7)。
矩阵伪逆和各个正时间有理分段流均可测，零时极限也可测。
可取给定两片的转移版本，对有限平移群平均，仍保持 (7) 的条件不等式及所需的边缘。这里没有假定能以固定计算费用实现条件抽样。

## 2　三维的直接后果

以 \(G_j=\sum_{i<j}(I-H/12)^i/12\) 从某点读起。
[格林核](../physical-relative102/GREEN.md) 的自由主界给列平方和
\(C\sqrt j\)，因此 \(G_j S\) 对应的同一高斯耦合逐点误差在 \(L^p\)
至多 \(C_p\epsilon j^{1/4}\)，\(1\le j\le L_{\min}^2\)。
这份边高斯沿同一根位置及所有格点共用。两次独立条件重抽各自使用一份。
下文只需取 \(p=2\)。三维格林卷积本身有界，
故只要另付慢部，就能得到整个后验的联合涨落。
