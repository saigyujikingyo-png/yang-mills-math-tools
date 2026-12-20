# 高斯厚带的原时距标定

本页另取实自由高斯场。它用于检验所付时距、强弱阈值和首常数。
没有把 Wilson 场的端点换成自由场。下界允许任意非高斯、两端不同的乘积分量。
有关高斯共同信息和热流熵不等式的原作见 [SOURCES](SOURCES.md)。

## 1　有限模态的单次双端界

设 \(P\) 为一对联合高斯向量的律。分别用本地可逆白化和奇异值分解，
得到 \(M\) 对独立的标准高斯对，相关 \(0\le\theta_i<1\) 可以各不相同。
去掉无关的独立模态不改变 \(r_\epsilon\)。定义
\[
 W=\sum_{i=1}^M\operatorname{atanh}\theta_i,\quad
 V=\sum_{i=1}^M\frac{2\theta_i}{1+\theta_i}\le2W,\quad
 c=-\log(1-\epsilon).
\]
当 \(0<\epsilon<1\) 时
\[
 \boxed{\quad
 W-2\sqrt{2Mc}-3c\ \le\ \log r_\epsilon(P)\
 \le W+\sqrt{2Vu}+u+2\log(1/\epsilon)+\log 2,\quad
                         u=\log(2/\epsilon).
 \quad}                                                           \tag{47}
\]
下端可对任意所选的模态子集单独使用，届时只用该集合的 \(M,W\)。
上端也适用可列模态且 \(W<\infty\) 的情形。
前项 \(W\) 是熟知的高斯 Wyner 共同信息。这里给的是随模态数、相关、误差
同时变化的单次总变差界。

### 上端

逐模态令
\[
 X_i=\sqrt{\theta_i}\,Z_i+\sqrt{1-\theta_i}\,\xi_i,\qquad
 Y_i=\sqrt{\theta_i}\,Z_i+\sqrt{1-\theta_i}\,\eta_i
\]
其中所有右侧基本变量是独立标准高斯。
这也正是 (2) 的归一版本。去均值逐点对数核的第 \(i\) 个系数为
\(\theta_i/(1-\theta_i^2)\)，输出标号作单坐标缩放后即为上述 \(Z_i\)。
给 \(Z_i\) 后两端独立。
只有 \((X_i+Y_i)/\sqrt{2(1+\theta_i)}\) 和 \(Z_i\) 有相关，
相关系数为 \(\rho_i=\sqrt{2\theta_i/(1+\theta_i)}\)。
直接把这两个标准变量取和差并归一，得到独立标准高斯 \(A_i,B_i\)，
则联合对独立的对数似然比为
\(\operatorname{atanh}\theta_i+\rho_i(A_i^2-B_i^2)/2\)。
因此 (3) 中的 \(i\)（此处记成 \(L\)）满足
\[
       \log E e^{t(L-W)}
        =-\tfrac12\sum_j\log(1-t^2\rho_j^2)
        \le V t^2/(2(1-t)),\quad 0<t<1 .
\]
取 \(t=\sqrt{2u}/(\sqrt V+\sqrt{2u})\) 给
\(\Pr(L>W+\sqrt{2Vu}+u)\le e^{-u}\)。\(V=0\) 时直接取独立。
代入 (3)，取项数为 \(\exp(W+\sqrt{2Vu}+u)/\epsilon^2\) 向上取整。
若 \(W<\infty\) 且有可列模态，则有限前缀似然比在独立底下为非负鞅，
相对熵至多 \(W\) 保证一致可积，极限为全列密度。
在联合律下居中对数级数按二范及几乎处处收敛，因为方差和为 \(V\)。
对指数矩用 Fatou，结论不变。

### 一个带相关参数的熵不等式

对任意实 \(M\) 维向量对 \((X,Y)\) 的律 \(L\)，给正数 \(\lambda_i\)
和 \(0<s<1\)，有
\[
 h_L(X,Y)\le
   \sum_i\left[\log(2\pi\lambda_i)+\frac{E_L(X_i-Y_i)^2}{2\lambda_i}\right]
       +\frac{M\phi(s)+I_L(X:Y)}s .                               \tag{48}
\]
这里 \(\phi\) 同 (46)，\(h\) 表示微分熵。只需各项有限。

给出证明。取参考联合高斯 \(G\)，不同对独立，
第 \(i\) 对的两端方差均为 \(\lambda_i/(1-s)\)，相关为 \(s\)。
则
\[
       D(L_X\Vert G_X)+D(L_Y\Vert G_Y)\le(1+s)D(L\Vert G).
\]
将 \(G\) 白化为标准高斯，两侧各自标准化的投影矩阵记为 \(B_X,B_Y\)。
各矩阵的行正交归一，且 \(B_XB_Y^*=sI\)，所以
\(B_X^*B_X+B_Y^*B_Y\le(1+s)I\)，可看上下合并矩阵的行 Gram。
对标准高斯底的光滑正密度 \(f\)，投影后的相对对数梯度为
\(B_X\nabla\log f\) 在该投影下的条件均值，沿正交补积分即可。
条件 Jensen 及矩阵不等式因此给两边相对 Fisher 信息之和的相同上界。
沿标准 Ornstein–Uhlenbeck 流积分，投影与该流交换。
具体地，流把输入 \(Z\) 换成 \(e^{-t}Z+\sqrt{1-e^{-2t}}\,N\)，
其生成元 \(\Delta-z\cdot\nabla\) 分部积分给
\(-dD(f_t)/dt=\int\|\nabla\log f_t\|^2 f_t\,d\gamma\)。
对上下有界且正下界的密度，先从任意正时刻积分至无穷，
极限密度趋一，熵趋零，再令起点趋零。
一般有限相对熵时把 \(f\) 截到 \([1/n,n]\) 并归一，
右侧熵收敛，左侧用下半连续性。这就证明上式。
最后展开两个高斯密度，利用
\(-\log(1-s)+(1+s)\log(1-s^2)/(2s)=\phi(s)/s\)，得到 (48)。

### 下端

给任一误差至多 \(\epsilon\) 的 \(r\) 项混合 \(Q\)，
令 \(H=(P\wedge Q)/(1-{\rm TV}(P,Q))\)。
按 \(Q\) 的后验添分量 \(J\)，则
\[
 D(H_{XY}\Vert P)\le c,\qquad D(H_{XYJ}\Vert Q_{XYJ})\le c,\qquad
                         I_H(X:Y\mid J)\le c .
\]
最后一步逐分量用乘积参考作熵分解。
每个 \(H_{XY\mid J=j}\) 由有限常数乘 \(P\) 支配，
故二阶矩和相关高斯参考熵有限，(48) 可逐项使用。
取 \(\lambda_i=1-\theta_i\)，定义
\[
 A_i=(X_i+Y_i)/\sqrt{2(1+\theta_i)},\qquad
 B_i=(X_i-Y_i)/\sqrt{2(1-\theta_i)} .
\]
它们在 \(P\) 下为独立标准高斯。用 \(D(H\Vert P)\) 展开 \(h_H(X,Y)\)，
再减去 (48) 给的 \(h_H(X,Y\mid J)\) 上端，得
\[
 \log r\ge I_H(J:X,Y)\ge
 W-\tfrac12 E_H\sum_i(B_i^2-A_i^2)-c-\frac{M\phi(s)+c}{s}.
\]
第一份误差由相对熵变分和
\(\log E_P \exp[t\sum_i(B_i^2-A_i^2)/2]=-(M/2)\log(1-t^2)\)
至多为 \(\sqrt{2Mc}+c\)，用上端同一 \(t\) 并换 \(V,u\) 为 \(M,c\) 即可。
取 \(s=\sqrt{1-e^{-2c/M}}\)，最后一项等于
\(M\operatorname{atanh}s=c+M\log(1+s)\le c+\sqrt{2Mc}\)。
这证明 (47)，全程没有假设近似律保留高斯边缘或坐标独立。

## 2　一只圆上两条完整带

先只取一个频率 \(\omega>0\)。时间协方差正比于
\(e^{-\omega t}+e^{-\omega(R-t)}\)，按原圆周期延拓。
仍用 (24) 的 \(w_X,w_Y,b,d\)，两个空距均正。
高斯 Markov 桥给定端点后各段独立，故只要两个端点对。
可直接用周期路径上每个长 \(s\) 区间的转移权
\(\exp[-(y-e^{-\omega s}x)^2/(2(1-e^{-2\omega s}))]\)
相乘来验证。这个乘积的环状协方差由各段卷积得到上式。
设本模态两带的典型相关系数为 \(q_1,q_2\)，缺少的记成零。
则
\[
 \boxed{\quad
 \operatorname{atanh}(e^{-\omega b})\le
 W_{XY}=\sum_{j=1}^2\operatorname{atanh} q_j
 \le \operatorname{atanh}(e^{-\omega b})+
                         \operatorname{atanh}(e^{-\omega d}).
 \quad}                                                           \tag{49}
\]
两带等宽时右式精确取等，任意厚度都成立。
下端只看相距 \(b\) 的内端点即可，相关至少 \(e^{-\omega b}\)。

证右端。简记 \(c_s=\coth(\omega s), h_s=\operatorname{csch}(\omega s)\)。
两栏端点按 \((x_1,x_0),(y_0,y_1)\) 排列，正宽度下由上述转移权得到精度矩阵
\[
 \begin{pmatrix} A_{w_X}&-D\\-D&A_{w_Y}\end{pmatrix},\qquad
 A_w=\tfrac12\begin{pmatrix}c_b+c_w&-h_w\\-h_w&c_d+c_w\end{pmatrix},
 \qquad D=\tfrac12\operatorname{diag}(h_b,h_d).
\]
分别把对角块化为单位矩阵，再对非对角块作奇异值分解，
每个二元精度块的负非对角元即为相关。
所以 \(q_j\) 是 \(A_{w_X}^{-1/2} D A_{w_Y}^{-1/2}\) 的奇异值。
若两宽均为 \(w\)，这个矩阵正定，故
\[
 2 W_{XY}=\log\frac{\det(A_w+D)}{\det(A_w-D)}
      =-\log[\tanh(\omega b/2)\tanh(\omega d/2)] .
\]
用 \(c_s\pm h_s=\coth(\omega s/2),\tanh(\omega s/2)\)
和 \(c_w^2-h_w^2=1\) 展开即得，所有带宽依赖相消。
等宽公式中的比较矩阵只是一份代数式，无需替换原圆上的时间点。

若宽度不同，写 \(L_w=A_w^{-1/2}D^{1/2}\)，
对每个奇正整数 \(p\) 用 Schatten Hölder 和算术几何平均，
\[
 \|L_{w_X}L_{w_Y}^*\|_p^p
 \le \tfrac12\bigl(\|L_{w_X} L_{w_X}^*\|_p^p
                   +\|L_{w_Y} L_{w_Y}^*\|_p^p\bigr).
\]
按 \(\operatorname{atanh}\) 的正项级数求和即得右端。
宽度趋零时，在 \(A_w\) 的和差基中，差方向的对角元趋无穷，
和方向对角元趋 \((c_b+c_d)/4\)，交叉项有界。
故 \(A_w^{-1}\) 趋于只保留相同端点的秩一极限，
收缩后的跨栏矩阵就是直接认同两端点得到的矩阵。
两带均为零宽时也可直接用
\(\operatorname{atanh}[(r_b+r_d)/(1+r_b r_d)]
 =\operatorname{atanh}r_b+\operatorname{atanh}r_d\)，\(r_s=e^{-\omega s}\)。

## 3　三维空间的体积极限和阈值

取边长 \(R\) 的三维空间环面，加同长时间圆。
自由实标量质量 \(m>0\) 固定。实正交傅里叶基的模态可按
\(k\in\mathbb Z^3\) 计数，一对相反的非零频率记两份实模态，
\(\omega_k=\sqrt{m^2+(2\pi |k|/R)^2}\)。
场按可列模态的路径定义，不使用分布场的逐点值。
取 \(b=C\log R+O(1)\)，\(C>0\)，且 \(d-b\to\infty\)，其余带宽任取。
对每个固定 \(0<\epsilon<1\)，有
\[
 \boxed{\quad
 \begin{array}{ll}
 Cm<3/2:&
 \displaystyle\log r_\epsilon\sim
        R^3\left(\frac{m}{2\pi b}\right)^{3/2} e^{-m b},\\
 Cm\ge3/2:& r_\epsilon=1\quad\text{从某盒起成立。}
 \end{array}
 \quad}                                                           \tag{50}
\]
证明先算
\[
 S_b=\sum_k e^{-b\omega_k}
        \sim R^3(m/(2\pi b))^{3/2}e^{-mb}.
\]
在 \(p=2\pi k\sqrt b/R\) 的网格上，去掉 \(e^{-mb}\)，
被积函数为 \(\exp[-|p|^2/(\sqrt{m^2+|p|^2/b}+m)]\)。
网距趋零，紧集上一致趋于 \(\exp[-|p|^2/(2m)]\)，
且在 \(b\ge1\) 时有统一指数尾，按单位立方格求和可一致去掉大球外部。
这证明等价式，固定任意 \(\omega_k\le m+\xi\) 的正窗宽也给同一首项。
由 (49)，\(S_d\le e^{-m(d-b)}S_b\)，\(\operatorname{atanh}x/x\) 在小量上一致趋一，
故全部模态 \(W\sim S_b\)。

若 \(Cm<3/2\)，固定窗内至多 \(O(R^3)\) 个模态。
只取内端点并对该窗用 (47) 下端，\(O(R^{3/2})\) 的损失为 \(o(S_b)\)。
对所有模态用 (47) 上端也只损失 \(o(S_b)\)。
若 \(Cm\ge3/2\)，用 \(\log\cosh x\le x^2/2\) 及 (49) 得
\[
 I(X:Y)=\sum_{k,j}\log\cosh(\operatorname{atanh}q_{k,j})
      \le\tfrac12\sum_k W_{XY,k}^2
      =O(S_{2b})=O(R^{3-2Cm}b^{-3/2})\longrightarrow0 .
\]
给端点后带内独立，等式对完整带成立。
故真边缘积已达所需误差。临界点的 \(b^{-3/2}\) 使第二条仍然成立。
该例解释了为何只从某个低能窗得到正谱权，
并不足以在任意 \(C\) 下都要求固定误差的 \(R^{3-Cm}\) 级别对数正秩。
