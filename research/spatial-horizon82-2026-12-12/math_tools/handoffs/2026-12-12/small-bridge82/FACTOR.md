# \(SU(N_c)\) 满阶中心扭转的绝对前因子

沿用 [SHARP](SHARP.md) 的固定空间格、固定忠实酉表示、\(V=\prod_i L_i\)、\(h=\beta^{-1/2}\) 及
\(\tau=nh\in[\tau_-,\tau_+]\subset(0,T_{\rm st})\)。设 \(G=SU(N_c)\)，
\(\zeta\in Z(G)^3\) **作为三元组的阶**为 \(N_c\)。记
\(\Lambda=e^{-F_0},\ \widehat Y_n=(\lambda_0/\Lambda)^nY_n\)，
\(D_*=\min_{\zeta q=q}D(q)\)。取一个固定点，用 (U23) 的水平正交坐标 \(x\) 在该点置零。写
\[
 H_0=D_{\rm loc}''(0),\qquad
 R=\text{该处中心扭转在水平坐标的微分},\qquad k=3(N_c-1).
\]
两矩阵在复化上可同时酉对角化。记联合本征值为
\((\lambda_b,e^{\mathrm i\gamma_b})\)，\(1\le b\le k,\ -\pi<\gamma_b\le\pi\)。定义
\[
 C_\tau(\lambda)=
 \begin{cases}
 \cosh(\tau\sqrt{\lambda}),&\lambda\ge0,\\
 \cos(\tau\sqrt{-\lambda}),&\lambda<0.
 \end{cases}
\]
则在上述区间一致地有
\[
 \boxed{\quad
 e^{nD_*}(\lambda_0/\Lambda)^nY_n(\zeta)
   =N_c^2\prod_{b=1}^k
      \left[2\big(C_\tau(\lambda_b)-\cos\gamma_b\big)\right]^{-1/2}
      \big(1+O_*(h)\big).
 \quad}                                                            \tag{U30}
\]
这里每个方括号有一致正下界，平方根取正。\(O_*\) 只隐去 \((1+|\log h|)\) 的固定幂。
按 [REDUCE (12)](../spatial-shape72/REDUCE.md) 取首簇，
\(-\log(\lambda_0/\Lambda)=\kappa E_0+O(\kappa^2)\)，
\(\kappa=h^{2/3}V^{-1/3}\)。故将左端的 \((\lambda_0/\Lambda)^n\) 换成
\(e^{-n\kappa E_0}\) 仍给同一绝对前因子，余项为相对 \(O(h^{1/3})\)。
首值取精确值时才用 (U30) 原余项。

## 1　分支、固定轨道和整条管

每个交换酉三元组可同时对角化，且总能调整对角化矩阵的行列式为一。因而此处只有环面分支，规商等价于共同特征值三元组的无序多重集。固定点必为一条自由轨道
\[
       t,\ \zeta t,\ldots,\zeta^{N_c-1}t,\qquad
       t_i^{N_c}\zeta_i^{N_c(N_c-1)/2}=1\quad(i=1,2,3).
\]
每轴有 \(N_c\) 份起点选择，恰有 \(N_c\) 个同时循环移位给同一点集，故共有 \(N_c^2\) 个固定规轨道。分别给每轴乘中心元使这些轨道彼此等距对应，保持全部核和 \(D\)，所以它们全取到 \(D_*\)。每个共同特征值重数一，稳定子为极大环面。固定一种排序后，实现中心乘法的置换唯一，是 \(N_c\) 循环。故 \(R\) 是该循环或其逆在三份无迹对角空间上的作用，无固定向量。即使某一轴本身有重数也不产生额外的置换。

固定上述一个规轨道的代表。令 \(\mathscr G=G^V,\ H\) 为嵌入各站的同一对角环面，\(\mathscr B=\mathscr G/H\)，\(\mu\) 为 Haar 概率的商。按 [SPEED (1479)](../small-shape81/SPEED.md) 取对角常边代表
\(\Gamma(x)=Y_{\rm aff}(x_*+\mathsf A^{-1}x)\)，\(\mathsf A\) 在三轴的倍率为 \(\sqrt V/L_i\)。
对 \(|x|<2\epsilon\)，稳定子恰为同一 \(H\)。确实平行站点规变由根点决定，根点必须在对角环面，沿对角边平移后仍为同一元。取 \(\epsilon\) 足够小，使所选排序的每个共同特征值只在自身的分离邻域走动。于是
\[
        Y(u,x)=u\cdot\Gamma(x),\qquad u\in\mathscr B
\]
给出整条规轨道附近的单射参数。横截独立性及平坦集恰被铺满由 [SHARP §1](SHARP.md) 的秩计算和隐函数定理给出。用相对紧的小管并在各轨道间取互不相交的管。由 [SPEED (1484)](../small-shape81/SPEED.md)，有单个 \(w\in N_{\mathscr G}(H)\) 使
\[
      \zeta Y(u,x)=Y(u w,Rx),\qquad
      d{\rm vol}_{\mathcal M}(Y)=V_g(x)\,d\mu(u)\,dx,\qquad
      V_g(Rx)=V_g(x).                                               \tag{U31}
\]
其中 \(\mathcal M\) 是管内平坦表流形，\(V_g(x)\) 为该规轨道的 Riemann 体积。第一式也可由循环置换后补固定整格对数的站点对角规变直接得到。第二式使用水平速度与规方向正交、水平度量为单位阵及规不变性。右乘 \(w\) 是商空间上的保测变换。

沿用 (U23) 的维数 \(p=V\dim G-(N_c-1)\)，\(N=3V\dim G\)，\(f=N-p-k\)。设 \(N_Y\mathcal M\) 是流形在全表空间 \(\mathcal X\) 内的法空间。用
\(X=\Psi(Y,z)=\exp_Y z\)，\(z\in N_Y\mathcal M\)，取 Riemann 管坐标。最近平坦表 \(Y\) 唯一，端点变换 \(\mathcal O=g\cdot\zeta\) 保持管结构。体积及磁 Hessian 为
\[
 \begin{split}
 dX &= j_G^{3V} V_g(x)\,d\mu(u)\,dx\, j(Y,z)\,dz,\qquad
          j(Y,z)=1+\ell_Y(z)+O(|z|^2),\\
 H_Y&=J_Y^*J_Y\big|_{N_Y\mathcal M}\ge cI,\qquad
 F(Y)=\tfrac12\operatorname{Tr}\omega(H_Y)=F_0+D_{\rm loc}(x).
 \end{split}
\]
这里 \(j_G\) 为概率 Haar 在正交指数坐标原点的密度，\(\ell_Y\) 线性，\(dz\) 为法空间欧氏体积。全程只使用各法空间及其间的等距变换，无需全局标架。

取 \(P_h=(1+|\log h|)^A\)，\(A\) 充分大。对全部 \(j\) 保留同一管内
\[
     |x_j|<\epsilon,\quad |z_j|\le hP_h,\quad
     |x_{j+1}-x_j|\le hP_h,\quad d_{\mathscr B}(u_j,u_{j+1})\le hP_h,
\]
最后两项取 \(j<n\)。商度量 \(d_{\mathscr B}\) 由 \(\mathscr G\) 上一个固定双不变度量给出。此域包括真实端点
\(x_n=Rx_0,\ u_n=g u_0 w,\ z_n=\mathcal O_* z_0\)。合计各管所丢为原正积分的相对 \(O(h^\infty)\)。事实上按 [SHARP §3](SHARP.md) 和 [UPPER (U21)](UPPER.md)，以指数小的例外概率，整条路都在某条管内预先选定的更小固定邻域中。再由 [LOCAL (A18)](../spatial-action81/LOCAL.md) 限制所有步价，法向正定性和管坐标的光滑逆即给其余限制。我们在这个新域上直接计算，故以下的截断正好按法向、水平和规坐标分开。

## 2　法向积分的逐步精度

固定 \(g\) 与所有底点 \(Y_j\)。写 \(z_j=h v_j\)。按 [TRANSFER (1006)](../small-flat71/TRANSFER.md)，
\[
 z_\beta=j_G(2\pi h^2)^{\dim G/2}(1+O(h^2)).
\]
原迹有 \(n\) 次空间 Haar 和 \(n\) 份 \(z_\beta^{-3V}\)，换元后常数为
\((2\pi h^2)^{-n(p+k)/2}(2\pi)^{-nf/2}(1+O(h))\)。
对一步 \(Y\to Y'\)，从被积函数提出
\[
      \exp\!\left(-|Y'-Y|^2/(2h^2)-(F(Y')+F(Y))/2\right).
\]
把余下的法向因子写成从 \(L^2(N_Y\mathcal M)\) 到 \(L^2(N_{Y'}\mathcal M)\) 的核
\[
 \begin{split}
 A(v',v)&=\frac{1_{\{|v|,|v'|\le P_h\}}}{(2\pi)^{f/2}}\,
        \sqrt{j(Y',hv')j(Y,hv)}\,e^{(F(Y')+F(Y))/2}\\
       &\qquad\cdot\exp\!\left(
         -\frac{|X'-X|^2-|Y'-Y|^2+S(X')+S(X)}{2h^2}\right).
 \end{split}                                                       \tag{U32}
\]
\(X=\Psi(Y,hv)\)，\(X'=\Psi(Y',hv')\)。端点变换保持 \(j\)，所以首末半份密度恰为初片一份。

在相邻法空间间采用正交投影的极分解所给的等距识别。若 \(\delta=|Y'-Y|=O_*(h)\)，投影的奇异值为 \(1+O(\delta^2)\)，因一个单位法向量投到另一法空间的正交补只有 \(O(\delta)\)。故两边的环境配对与识别后的欧氏配对之差为 \(O(\delta^2|v'||v|)\)。在此识别下 \(H'=H_{Y'}=H_Y+O(\delta)\)，本节局部记 \(H=H_Y\)，与 §1 的稳定子符号分开。记
\[
 m_H(v)=e^{-v^\top H v/4},\qquad
 A^0=e^{(F(Y')+F(Y))/2}m_{H'}\, k_{1,f}\, m_H ,
\]
其中 \(k_{1,f}\) 是单位协方差 Gaussian 卷积。截断内有一致展开
\[
       A(v',v)=A^0(v',v)
             \big(1+b(v',v)+O_*(h^2)\big),\qquad
       b(-v',-v)=-b(v',v),\qquad b=O_*(h).                          \tag{U33}
\]

核对电项所需的偶次误差。全表空间在表示的环境 Euclidean 空间中等距嵌入，因此
\[
     X=Y+h v+\tfrac12 h^2\,{\rm II}^{\mathcal X}_Y(v,v)
                            +O(h^3|v|^3),
\]
二阶项垂直整个 \(T_Y\mathcal X\)。与 \(Y'-Y\) 配对时，\(v\) 及二阶项均只得
\(O(\delta^2)\) 乘相应的 \(|v|\) 或 \(|v|^2\)，因为 \(Y,Y'\) 同在光滑 \(\mathcal M\) 且这两项都垂直 \(T_Y\mathcal M\)。在 \(Y'\) 端亦然。除以 \(h^2\) 后，线性配对为奇的 \(O_*(h)\)，二次配对已是 \(O_*(h^2)\)。法向弦长平方用上述极分解识别只差 \(O_*(h^2)\)，一次与二次的交叉为奇的 \(O_*(h)\)，其余误差 \(O_*(h^2)\)。磁项沿法向 Taylor 展开为
\(S(X)/h^2=v^\top H v/2+h Q_{3,Y}(v)+O(h^2|v|^4)\)，其中 \(Q_{3,Y}\) 为三次齐次式。连同体积一次项得到 (U33)。在截断之外，\(A^0\) 的 Hilbert–Schmidt 尾为 \(O(h^\infty)\)，由 \(H,H'\ge cI\)。

在相同矩阵 \(H'=H\) 时，\(A^0\) 自伴正半定、范数一，首向量为正的归一化偶函数
\[
     \psi_H(v)=c_H\exp[-v^\top (H+H^2/4)^{1/2}v/2].
\]
直接 Gaussian 积分给此式，亦见 [TRANSFER (1008)](../small-flat71/TRANSFER.md)。余谱范数一致小于一，由紧核严格正、首态单重和参数紧性。在相异 \(H',H\) 时，按该文 (1010) 或把 \(k_{1,f}\) 拆成两份半方差卷积，\(\|A^0\|\le1\)。光滑实函数
\(\langle\psi_{H'},A^0\psi_H\rangle\) 在对角取最大值一，故为 \(1+O(\|H'-H\|^2)\)。令 \(P_Y\) 投到 \(\psi_{H_Y}\)，\(Q_Y=I-P_Y\)。由 (U33) 及截断的反号对称性，
\[
 \begin{array}{ll}
 \langle\psi_{H'},A\psi_H\rangle=1+O_*(h^2),&
       \|Q_{Y'}AP_Y\|+\|P_{Y'}AQ_Y\|=O_*(h),\\
 \|Q_{Y'}AQ_Y\|\le q<1,&\|A\|_{\rm HS}\le C .
 \end{array}                                                       \tag{U34}
\]
首态按正号唯一选取，故末等距变换 \(\mathcal O_*\) 诱导的酉算子 \(U\) 恰把初片首态送到末片首态。

整条法向积分即
\(\operatorname{Tr}(U^{-1}A_{n,n-1}\cdots A_{1,0})\)。
在每片插入 \(P_Y+Q_Y\)。纯首态项为 \(1+O_*(nh^2)\)，纯余空间项以两份 Hilbert–Schmidt 范数上控为 \(C^2 q^{n-2}\)。混合项至少含一份秩一投影，故每项的迹绝对值以相应的块范数乘积为界。取正数 \(r_h=O_*(h)\) 支配两个交叉块，令 \(r_h^2\) 也支配首态块的误差。混合项总绝对值至多
\[
   \operatorname{Tr}
     \begin{pmatrix}1+r_h^2&r_h\\ r_h&q\end{pmatrix}^{\!n}
                       -(1+r_h^2)^n-q^n=O(n r_h^2).
\]
最后等式由两根分别为 \(1+O(r_h^2),q+O(r_h^2)\) 且 \(nr_h^2=o(1)\)。
因此提出底点因子后，整圈法向积分为 \(1+O_*(h)\)，一致于全部保留底点和 \(g\)。余下 \(\Lambda^{-n}\) 与频率项合成 \(e^{-\sum_{j<n}D_{\rm loc}(x_j)}\)。

## 3　规积分的体积配平

固定全部水平坐标。上一节余项一致且底点核为正，所以先以相对 \(O_*(h)\) 去掉该余项。此时末规变 \(g\) 只经 \(u_n=g u_0 w\) 出现。对每个 \(u_0\)，Haar 概率 \(dg\) 的推前恰为 \(d\mu(u_n)\)。剩余稳定子方向的条件测度质量为一。故 \(u_0,\ldots,u_n\) 在底测度下各取独立的商 Haar 概率，体积因子 \(V_g(x_j)\) 有 \(n\) 份，取 \(j<n\)。

令 \(\Delta x=x'-x\)，\(x_m=(x+x')/2\)。提出水平步因子
\((2\pi h^2)^{-k/2}e^{-|\Delta x|^2/(2h^2)}\)。
规行积分与出发点 \(u\) 无关。平移到单位陪集，在 \(\mathfrak h^\perp\) 取正交 \(a\) 使目标陪集为 \(e^a H\)，此处 \(\mathfrak h=\operatorname{Lie}H\) 指 §1 的规稳定子李代数。商度量下 \(d_{\mathscr B}(H,e^a H)=|a|\) 在小球内精确成立，因为双不变度量的水平一参数子群投为测地线。记 \(d\mu(e^a H)=j_B(a)\,da\)，则行积分为
\[
 L_h(x,x')=(2\pi h^2)^{-p/2}
  \int_{|a|\le hP_h}j_B(a)
  \exp\!\left[-\frac{|e^a\cdot\Gamma(x')-\Gamma(x)|^2-|\Delta x|^2}
                       {2h^2}\right] da.
\]
沿曲线 \(t\mapsto e^{ta}\cdot\Gamma(x_m+t\Delta x)\) 在 \(t=\pm1/2\) 处取差。其弦长与上式相同，用 \(t=0\) 的导数作差时二阶抵消。由水平正交，
\[
 |e^a\cdot\Gamma(x')-\Gamma(x)|^2
    =|\Delta x|^2+a^\top G(x_m)a
                    +O\big((|a|+|\Delta x|)^4\big),
\]
\(G(x_m)\) 为在单位陪集的规速度 Gram 阵，一致正定。在 (U31) 取该点给
\(\sqrt{\det G(x_m)}=V_g(x_m)j_B(0)\)。
\(j_B\) 的一次项在对称积分中消失，且截断外 Gaussian 尾超多项式小，故
\[
 L_h(x,x')=\frac{1+O_*(h^2)}{V_g(x_m)},\qquad
       \prod_{j<n} V_g(x_j)L_h(x_j,x_{j+1})=1+O_*(h).              \tag{U35}
\]
第二式中 \(\log V_g(x_m)\) 换成相邻两端对数平均只差 \(O(|\Delta x|^2)\)，求和后首末值相同。实际积分从 \(u_n\) 向前逐行进行，最后 \(u_0\) 质量一。这样同时处理了整条规轨道、末片规变和稳定子体积。

## 4　水平扭转行列式和绝对常数

乘回 \(e^{nD_*}\)，每个管只剩 [SHARP (U26)](SHARP.md) 的水平积分及相对 \(O_*(h)\) 的误差，积分域为
\(|x_j|<\epsilon,\ |\Delta x_j|\le hP_h\)。由于 \(D_{\rm loc}(Rx)=D_{\rm loc}(x)\) 且 \(R\) 无固定向量，\(\nabla D_{\rm loc}(0)=0\)，\(H_0\) 与 \(R\) 对易。由 (U27)，
\(\lambda_b\ge-\gamma_b^2/T_{\rm st}^2\)。因此对某个固定小 \(\eta>0\)，用 \(H_0\) 或 \(H_0-\eta I\) 作势 Hessian 时，水平二次型均一致下界于纯差分的一个正比例。

先在全空间算二次积分。对任意上述联合本征值，差分作用给精确的行列式因子
\[
 \begin{split}
 \prod_{\nu=0}^{n-1}
  \left[4\sin^2\!\left(\frac{2\pi\nu+\gamma}{2n}\right)+h^2\lambda\right]
   &=2\big[T_n(1+h^2\lambda/2)-\cos\gamma\big]\\
   &=2\big[C_\tau(\lambda)-\cos\gamma\big]+O(h^2).
 \end{split}                                                       \tag{U36}
\]
\(T_n\) 为第一类 Chebyshev 多项式，第一行由根和首项系数对照，重根用连续性。第二行按 \(\lambda\) 的符号展开逆双曲余弦或反余弦。对 \(H_0-\eta I\) 也可用同式，取 \(\eta\) 足够小即有 \(\tau_+\sqrt{\max(0,\eta-\lambda_b)}<|\gamma_b|\)。这说明两份 Gaussian 归一常数均上下有界。实积分取每个因子负二分之一次幂，复化后恰列出 \(k\) 个方向，保留共轭重数。

为控制二次近似，缩小固定管使
\(D_{\rm loc}(x)-D_*\ge x^\top(H_0-\eta I)x/2\)。两份 Gaussian 均有单片协方差 \(O(h)\)，步差协方差 \(O(h^2)\)。确实由二次型下界只需看纯差分，在 \(x_n=Rx_0\) 下其增量相互独立、方差 \(h^2\)，而
\(x_0=(R-I)^{-1}\sum_{j<n}\Delta x_j\)。
故 \(\max_j|x_j|>\sqrt h P_h\) 或 \(\max_j|\Delta x_j|>hP_h\) 的 Gaussian 积分为 \(O(h^\infty)\)。前者也控制管内原积分在该小球外的尾。剩余对称域内，势的三次项之和为奇的 \(O_*(\sqrt h)\)，四阶余项之和为 \(O_*(h)\)。指数展开后一次奇项积分为零，其平方和其余误差贡献至多相对 \(O_*(h)\)。由 (U36) 得单管所述行列式乘积，最后合计 §1 的 \(N_c^2\) 条等价、互不相交的管，证明 (U30)。

检验常数时可在右端取形式极限 \(\tau\downarrow0\)。单个循环在无迹对角空间上有 \(\det(I-R_{\rm one})=N_c\)，故三轴合计给 \(N_c^2/N_c^3=1/N_c\)。这只是前因子函数的边值，未把误差一致性延伸至 \(\tau=0\)。若标号阶不足 \(N_c\)，固定点可能有未破缺的非阿贝尔方向，本页不作此时的前因子断言。

