# 条件得分与三维自由核

沿用 [README](README.md)。所有矩阵取实 Frobenius 范数。
\(R=\operatorname{Ad}\)，\(J(a)w=2a\times w\)，
\(P_e=q_uY_e q_v^{-1}X_e^{-1}\)，\(a_e=\operatorname{Im}P_e\)。
撇号表示换用 \(q'\)。记
\[
 Q_x=R(q_x),\quad A_x=Q'_x-Q_x,\quad D_x=Q'_xQ_x^{-1}-I,\qquad A=DQ .
\]
特别地
\[
 D_x=J(s_xv_x)+2[v_x]_\times^2,\quad
 |D_x|^2=8|v_x|^2,\quad |\operatorname{sym}D_x|^2=8|v_x|^4 .           \tag{2}
\]
用 \(\|f\|_2^2=E\,|\Lambda|^{-1}\sum_{x\in\Lambda}|f_x|^2\)，边表按正边和除以顶点数。
对平移等变的顶点表，这等于任一点的均方。以下
\[
 t=\lfloor\min(\beta^{3/4},L^2/16)\rfloor,\qquad
                        m=\epsilon+\|D\|_2.
\]

## 1　热核与相对梯度

用 \(d f(e)=f_u-T_e f_v\)，\(H=d^*d\)，
\(K=I-H/12,\ G_j=(I+K+\cdots+K^{j-1})/12\)。
按下标使用三种正交运输
\[
 T^X_e w=R(X_e)w,\quad
 T^D_e M=R(X_e)M R(X_e)^{-1},\quad
 T^{XY}_e M=R(X_e)M R(Y_e)^{-1}.
\]
均有 \(0\le K\le I\)。沿惰性随机游走搬运，核范数由自由 \(j\) 步概率 \(p_j\) 支配。
在 \(0\le j\le 4t+2\) 上，\(\max p_j\le C(1+j)^{-3/2}\)。
在距起点各坐标不超过 \(\sqrt j\) 的立方内，充分大 \(j\) 时
\(p_j\ge c j^{-3/2}\)。确实 Fourier 乘子为
\(b(k)=1-\sum(1-\cos k_i)/6\in[0,1]\)，由 \(b(k)\le e^{-c|k|^2}\)
在环面求和给上端。下端先在无限格积分，令 \(k=h/\sqrt j\)，
被积振幅趋 \(e^{-|h|^2/12}\) 且由高斯支配，Fourier 变换在所述紧集上一致趋正，
再加上其余周期平移项。

基本恒等式为 \(R(P'_e)=(I+D_u)R(P_e)(I+T^D_eD_v)^*\)。
右乘 \(I+T^D_eD_v\)，用 \(|R(P)-I-J(a)|\le C|P-1|^2\)，得
\[
 d_DD=J(a'-a)+F,\quad
 |F_e|\le C h_e(h_e+|D_u|+|D_v|),\quad h_e=|P_e-1|+|P'_e-1|.
\]
由真面指数矩，截到 \(h_e\le\epsilon\log\beta\)，余尾小于任意固定逆幂。
\(\|G_{D,t}d_D^*\|_{\rm op}\le C\sqrt t\) 由谱定理，且
\(\epsilon\sqrt t\log\beta=o(1)\)。因 \(J\) 交织 \(X,D\) 运输，有
\[
 \boxed{D=B+J(\zeta_t)+o_{L^2}(m)},\qquad
 B=K_D^tD,\qquad \zeta_j=G_{X,j}d_X^*(a'-a).                       \tag{3}
\]
将 \(t\) 换成 \(2t\) 也成立。注意这里在完整周期格上使用有限时长，未反演空间零模。

## 2　两份条件方差相加

给 \(X,Y\)，取任意只读它们的虚四元数表 \(f\)。以
\(q_x\mapsto e^{u f_x}q_x\) 求导。缝作用 \(S=\sum_e(1-\operatorname{Re}P_e)\)
的一阶导为 \(\langle a,d_X f\rangle\)，二阶导为
\[
 S''_f=\sum_e\big\{\operatorname{Re}P_e|d_X f(e)|^2
               +2 a_e\cdot(f_u\times R(X_e)f_v)\big\}.
\]
Haar 分部积分及条件独立给
\[
 E_*\langle a'-a,d_X f\rangle^2=2\epsilon^2 E_*S''_f,\quad
 S''_f\le C\sum_e\big(|d_X f(e)|^2+|a_e|^2 |f_u|^2\big).           \tag{4}
\]
这里的内积为未平均的有限和。给 \(1\le j\le k\le 2t\)，取
\(f=(G_{X,k}-G_{X,j})\delta_x w,\ |w|=1\)。
谱乘子给
\[
 \sum_e|d_X f(e)|^2
 \le\langle\delta_x w,(G_{X,k}-G_{X,j})\delta_x w\rangle
 \le C(1+j)^{-1/2}.
\]
第二项用 \(|f(u)|\le\sum_{\ell<k}p_\ell(x,u)/12\)。
此确定上端的平方和至多 \(C\sqrt k\)，因为
\(\sum_{\ell,r<k}(1+\ell+r)^{-3/2}\le C\sqrt k\)。
故含 \(a\) 的一项期望至多 \(C\epsilon^2\sqrt k\)。允许 \(j=0,\ G_0=0\)，得到
\[
 \epsilon^{-2}\|\zeta_k-\zeta_j\|_2^2
       \le C[(1+j)^{-1/2}+\epsilon^2\sqrt k].                      \tag{5}
\]
由 (3) 在 \(t,2t\) 和 (5)，
\[
 \|\zeta_t\|_2=O(\epsilon),\qquad
 \|(I-K_D^t)B\|_2=o(m),\qquad \|d_D B\|_2\le C t^{-1/2}\|D\|_2 .     \tag{6}
\]

## 3　首项

先固定 \(j\)。对 \(f=G_{X,j}\delta_x w\) 用 (4) 及极化。
固定短路的 \(X\) 闭路趋于单位，且 \(E|a_e|=O(\epsilon)\)。
因此条件二阶矩除以 \(\epsilon^2\) 在外层 \(L^1\) 中趋于自由核
\(2G_{0,j}H_0G_{0,j}\) 的对应矩阵元乘同根的单位颜色矩阵。
这里下标 \(0\) 表自由运输。不同根先用一条最短折路 \(\gamma:x\to y\) 搬回。
相距大于 \(2j+2\) 的两个测试支撑不交，交叉项严格零。令 \(j\to\infty\)，
(5) 及 Cauchy 控制替换误差。自由核乘子为
\((1-b^j)^2/[2\sum(1-\cos k_i)]\)，支配函数可积，故 Fourier 系数一致收敛。
若 \(z\) 为 \(y-x\) 的最短代表，则
\[
 \sup_{x,y} E\big|
    \epsilon^{-2}E_*(\zeta_{t,x}\zeta_{t,y}^{\mathsf T})
                 -2g(z)R(X_\gamma)\big|\to0 .                     \tag{7}
\]
有限距离用固定短路，发散距离用有限测试的零交叉项及 \(g(z)\to0\)。
这一计算不需整个电场高斯，只需固定路趋平和 (4)。
[LOW](LOW.md) 将证明 \(\|B\|_2=o(\epsilon)\)。这一步不可从 (4) 单独推出。
