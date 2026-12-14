# 紧圆回路与横向 Gaussian 对照

[PACKING](PACKING.md) 与 [MERGE](MERGE.md) 的条件输入本身必须有动力学内容。下面检验两个层次。首例保留紧群原面权，第二例保留三维空间中自由的两个横向极化。没有把第二例等同于四维紧 \(U(1)\) Wilson 的非微扰极限。

## 1　紧 \(U(1)\) 上只有一条空间圈

取二维普通 Wilson 环面，空间 \(L\) 根边，时间 \(s\) 格步，\(P(e^{i\theta})=\cos\theta\)。物理态只依赖全环角。电卷积在荷 \(j\in\mathbb Z\) 的本征值除以平凡荷后是 \(c_j=I_{|j|}(\beta)/I_0(\beta)\)，局部 Gauss 平均迫使圈上所有边有同一荷。故
\[
 K_s=\sum_{j\in\mathbb Z} c_j^{Ls},\qquad
   p=K_{2s}/K_s^2 .
\]
由 [POSTERIOR §3](POSTERIOR.md)，只读任意真边子集，\(R_1=p\)。若读完整全环角，\(R_1=1\)。这是完整 Gauss 投影下的严格区分。即使同一根边的所有 \(c_j\) 随 \(\beta\) 上升，也没有从森林报告得到更大的成功率。[maxwell.py](maxwell.py) 在 \(\beta=2,L=s=4\) 用
\(I_j(2)=\sum_{h\ge0}1/[h!(h+j)!]\) 与有理尾给出真纯度的区间。

## 2　两个横向极化

考虑单位网距的三维离散环面，自由实向量势 \(x\) 限制在离散散度为零且去掉三根常量的空间 \(V\)。对偶动量同样限制。令
\[
 \Omega=(-\Delta_{\rm lat}+m_0^2)^{1/2}|_V,\qquad
 H=\tfrac12(-\Delta_V+x^T\Omega^2 x)
\]
其中 \(\Delta_{\rm lat}\) 是作用在位置指标的最近邻 Laplace 算子，\(\Delta_V\) 是构型空间的 Laplace 算子。\(m_0=0\) 时仍有 \(\Omega>0\)。取 \(T=e^{-sH/2}\) 使用 (10)。这个模型只用于严格的反向对照。

取任意线性报告，未定子空间为 \(W\subset V\)。例如报告空间盒外所有向量势坐标，则 \(W\) 是支撑在盒内的散度零、均值零子空间。以 \([M]_W\) 表压缩到 \(W\)。由谐振子 Gaussian 核有
\[
 \boxed{\displaystyle
    -\log R_1
      =\tfrac12\log
       \frac{\det [\Omega\coth(s\Omega/2)]_W}
            {\det [\Omega\tanh(s\Omega/2)]_W}.}                    \tag{27}
\]
注意先取矩阵函数再压缩。推导令 \(B=s\Omega/2\)。把
\(\exp[-(x^T\Omega\coth B\,x+y^T\Omega\coth B\,y-2x^T\Omega\operatorname{csch}B\,y)/2]\)
作为 \(T(x,y)\) 的振幅，省略只依赖 \(s\) 的因子。逐个本征方向代入热方程及短时点源即可核对。真端片 \(X\) 的精度矩阵为 \(2\Omega\tanh B\)，给定 \(X=x\) 后 \(f_x^2\) 的均值是 \(\operatorname{sech}B\,x\)，协方差是 \((2\Omega\coth B)^{-1}\)。对两份独立条件样本，
\[
 r(x,x')^2=\exp[-(x-x')^T\Omega\,\operatorname{csch}(s\Omega)(x-x')],
 \quad
 {\rm Cov}(x-x'\mid{\rm report})=[\Omega\tanh B]_W^{-1}.
\]
积分并用 \(\tanh B+2\operatorname{csch}(2B)=\coth B\)，得 (27)。空报告取 \(W=V\) 时恢复普通热纯度。多给信息只会增大 \(R_1\)，由条件均值的平方范数凸性可知。

## 3　立方空白必漏多少

设 \(m_0=0\)，\(W\) 包含支撑在一只边长 \(r\) 的立方内的全部散度零、均值零向量。存在绝对常数 \(b_*,c>0\)，对 \(s\ge1,\ r\ge b_*s\) 有
\[
            R_1\le \exp[-c(r/s)^3],\qquad
            M_n\le\sqrt{nR_1}.                                   \tag{28}
\]
证明把边长 \(b\) 的小立方装入空白，中间隔两层。每只立方内取一份标量
\(\varphi(x)=\prod_{j=1}^3 h(x_j/b)\)，\(h(u)=u^2(1-u)^2\) 在 \([0,1]\) 内，外面为零。以 \(D_j^-\) 表后向差分，向量
\((D_2^-\varphi,-D_1^-\varphi,0)\) 的散度及均值为零。后向差分的符号约定只须与格散度一致。\(h\) 的一阶导数 Lipschitz，二阶差分为 \(O(b^{-2})\)。在一块比例固定的内部区间一阶导数有正下端，因此向量平方范数至少 \(c_1 b\)，Dirichlet 能量至多 \(c_2/b\)。可向内缩一层以容纳差分；小立方间留足固定层使能量交叉项也为零。令 \(b=\lceil C s\rceil\)，\(C\) 充分大，得到维数至少 \(c_3(r/s)^3\) 的子空间，其 \(\Omega^2\) Rayleigh 商不超过 \(s^{-2}\)。

分子算子在 \(V\) 上至少 \(2/s\)，分母算子至多 \(s\Omega^2/2\)。所以广义本征值中至少上述个数不小于四，所有其余值不小于一。代入 (27)。第二式是逐个报告对前 \(n\) 个本征值作 Cauchy，再外平均。若仅给盒外坐标的函数或附独立噪声，也保留此上端。

对 [MERGE §3](MERGE.md) 的叶，空白中总有边长同阶的立方。要使漏失之和小于一，至多一叶能有 \(M_{n_i}\le1/2\)。于是
\[
  \sum_i\log n_i\ \gtrsim\ (R/s)^3 \qquad(s\asymp\log R).
\]
这排除了 (26) 要求的固定体积幂节省。只读一块小报告的 (18) 同样要面对一只宏观空白。故两条新判据没有把无质量的横向 Gaussian 情形误判为有隙。

反过来若 \(m_0>0\)，两个压缩算子的比至多 \(\coth^2(sm_0/2)\)。因此
\(1-R_1\le\dim(W)\log\coth(sm_0/2)\)。树上 \(0<\gamma<1/3\) 时所有叶的空白体积之和为 \(O(R^3)\)。\(s=C_0\log R,\ C_0m_0>3\) 就能使单个条件纯度的漏失总和趋零。这只校准了读数，没有把第 61 轮的 Wilson 相传递适用到 Gaussian 模型。

