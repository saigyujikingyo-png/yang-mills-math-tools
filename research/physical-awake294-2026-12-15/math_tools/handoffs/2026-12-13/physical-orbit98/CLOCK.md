# 第一个群别修正与一个相同的极值

本页只讨论固定不可约表示的大 \(t\) 展开。[WEYL](WEYL.md) 另有全荷估计。
\(G\) 取紧连通单李代数的任一全局型，或一维环面。沿用忠实酉表示 \(D\) 和其诱导度量。
正交基 \(e_i\) 给出 \(S_i=-i\,dD(e_i)\)，归一矩阵迹记为 \(\tau\)，
\(\operatorname{Re}\tau(S_iS_j)=\delta_{ij}\)。置
\[
 C_D=\sum S_i^2,\quad D_2=\tau(C_D^2),\qquad
 -\operatorname{tr}_{\mathfrak g}(\operatorname{ad}X)^2
                 =\kappa |X|^2,\quad d=\dim G .
\]
\(D\) 可以可约，\(\tau C_D=d\)。\(\kappa\) 为伴随 Casimir，圆群取零。

**结论。** 对任意固定 \(\lambda\ne0\) 有
\[
 {- \log c_\lambda(t)\over C_\lambda}
     ={1\over2t}+{b_D\over t^2}+O_{G,D,\lambda}(t^{-3}),\qquad
 b_D={D_2\over4d}-{\kappa\over16}
    ={1\over4}+{1\over16d}\sum_{ij}
       \tau\big(\{S_i,S_j\}-2\delta_{ij}I\big)^2 .                     \tag{22}
\]
末式 \(\tau\) 作用在矩阵平方上，\(\{S_i,S_j\}=S_iS_j+S_jS_i\)。
因此第一项出现显式非交换修正的阶数仍可能无法区分群。
基本 \(SU(2)\) 与标准圆群**都达到最小系数** \(1/4\)。
而 \(SU(n)\) 定义表示有 \(b_D=(n^2-2)/8\)，
实正交 \(SO(n)\) 定义表示有 \(b_D=n^2/16\)（单李代数情形）。
这里 \(b_D\) 是电核系数，与第 89 轮的端点压力函数无关。

## 1　消去四次矩

对表示 \(L\) 取同一李代数基，写 \(T_i=-i\,dL(e_i)\)。
\(\sum_i[T_i,[T_i,T_j]]=\kappa T_j\)，故
\(\sum_i T_i T_j T_i=(C_L-\kappa/2)T_j\)。
取李代数标准高斯 \(X\)，
\(Q_L(X)=\tau_L(\sum X_i T_i)^4\)，此处亦先取四次幂。
三种高斯配对给
\(E Q_L=3\tau_L C_L^2-(\kappa/2)\tau_L C_L\)。

把群积分写成 \(\exp(X/\sqrt t)\) 的局部坐标，单位元外只付指数误差。
Haar 密度中去掉体积常数后的二阶项为 \(-\kappa|X|^2/(24t)\)，
由 \(\det[\sinh(\operatorname{ad}X/2)/(\operatorname{ad}X/2)]\)
在重标后展开即得。相对于高斯，未归一权的一阶项为
\(b(X)/t=(Q_D(X)-\kappa|X|^2)/(24t)\)。
实归一角色的一阶项为 \(-C_\lambda |X|^2/(2dt)\)，
由不变二次型和迹确定，二阶项为 \(Q_\lambda/(24t^2)\)。
反演对称消去虚部。固定表示时可先在 \(|X|\le t^{1/12}\) 展开，
余项逐项用高斯矩控制，球外为超多项式小。

按同一分母相除，权重自身的二阶项抵消。利用
\(\operatorname{Cov}(|X|^2,Q_D)=4 E Q_D\) 得
\[
 c_\lambda=1-{C_\lambda\over2t}
 +{1\over t^2}\left({3C_\lambda^2-\kappa C_\lambda/2\over24}
              -{C_\lambda\over2d}{3D_2-\kappa d\over6}\right)+O(t^{-3}).
\]
取对数得 (22) 第一等式。第二等式来自
\(\sum_{ij}\tau(\{S_i,S_j\}^2)=4D_2-\kappa d\)，
再投到矩阵常数部分。对 \(SU(n)\) 用
\(-\operatorname{tr}_{\mathfrak g}\operatorname{ad}(X)^2=-2n\operatorname{Tr}X^2\)，
对 \(SO(n)\) 用 \(-(n-2)\operatorname{Tr}X^2\)，且两者均有 \(C_D=dI\)。
前一式也可在矩阵单位上取左右乘之差平方的迹，
后一式在 \(\wedge^2\mathbb R^n\) 上取 \(X\otimes1+1\otimes X\) 的平方迹。

## 2　何时取等

取等当且仅当 \(S_i\) 满足 Clifford 关系。
若 \(d\ge2\)，取 \(S_1,S_2\)，则 \(T=iS_1S_2\) 仍属于实线性像空间，
因为它是 \(i[S_1,S_2]/2\)。它与前两者正交，且 \(T^2=I\)。
任何与此三元组正交的像均同时与 \(S_1,S_2\) 反交换，故与 \(T\) 交换，
又与 \(T\) 反交换，必为零。因此 \(d=3\)。
\(S_2\) 将 \(S_1\) 的正负特征空间酉等距互换，在成对基中三元组分成 Pauli 块。
忠实性和连通性遂确定群为 \(SU(2)\)，允许基本表示的复本。
若 \(d=1\)，则生成元特征值均为 \(\pm1\)，给标准圆的正反向复本。
反之这些例子都取等。

## 3　到第三阶

圆群荷 \(n\ge1\) 取 \(n_0=0\)，基本 \(SU(2)\) 上不可约表示维数
\(n\ge2\) 取 \(n_0=1\)。两者恰有 \(c=I_n(t)/I_{n_0}(t)\)，
\(C=n^2-n_0^2\)。前者由 Fourier 展开，后者以球面径向积分和
\(\sin\theta\sin(n\theta)\) 的积化和差，再用 Bessel 递推。
\[
       -{\log c\over C}
        ={1\over2t}+{1\over4t^2}
             +{13-4 n_0^2-2 C\over48t^3}+O_n(t^{-4}).              \tag{23}
\]
直接在 \(t^2 I_n''+t I_n'-(t^2+n^2)I_n=0\)
代 \(I_n=e^t(2\pi t)^{-1/2}\sum_j A_j t^{-j}\)，
得 \(A_0=1,\ A_j=-(4n^2-(2j-1)^2)A_{j-1}/(8j)\)。
余项可由圆积分的同一高斯展开控制。扣除共享的线性 Casimir 项后，
第三阶常数在两群相差 \(1/12\)，方向为基本 \(SU(2)\) 的归一单边代价更小。
不存在由这一展开直接给出的正的四维额外质量。
