# 给出物理多带记录后的原微盒总轨道信息

## 1　真格结论

沿用 [SCORE](SCORE.md) 的固定 \(R\)、原律、\(\epsilon=\beta^{-1/2}\)、\(\ell=\log(2+\beta)\)、\(n,J,D,\omega\)。在盒心放一个边长 \(w\) 格步的四维顶点方盒 \(B_w\)，\(w\ge1\)。\(O_w\) 是其中所有原边在盒顶点群作用下的联合轨道，因而包括全部局部规范不变可测量。

以 \(d\ge1\) 为间距，在原格某个确定的直角分格中观测任意子集的正直段 \(W_f\)，每段为原边有序积。每条平行线上的段无重叠，不同平行线的横距至少 \(d\)。各向分格边长在 \([d,2d]\) 内，允许固定重数。\(d=1\) 包含观测整张原格。取
\[
    Y_f=tW_f+\sqrt t\,\xi_f,\qquad
    \xi_f\text{ 为独立标准实环境高斯},\quad td\le C_0\beta .
\]
只给 \(Y\) 和 \(\omega\)，外部包含距中心 \(20Jn+O(1)\) 格以外的全部原场。常数可依赖 \(C_0\) 及群和表示。\(d\le n\)、\(w\le n/100\)。存在固定 \(C,C_1\)，当 \(w^6\ell^{C_1}/\beta\) 充分小时，有
\[
 \boxed{\displaystyle
 I(O_w;\omega,Y)
    \ \le\ C\left[
        \frac{w^6\ell^{C_1}}{\beta}
         +\frac{t}{\beta}\,w(1+w/d)^3
              \right].}                                           \tag{10}
\]
没有付与报告总条数或厚度成正比的系数。固定倍物理厚度内任意确定数量的带、全周期的原细边、沿同一分格各自选择的粗边都包括在内。对重新布置的多个格网，应按实际平行线分别计费，不能只保留其中一个网的横距。离散格号和进一步后处理按数据处理同样成立。

例如第 64 轮[分离报告](../innovations64/NOISE.md)中有
\[
 \begin{array}{c|c|c}
   &\text{记录精度}& I(O_w;\omega,Y)=o_R(1)\text{ 的范围}\\\hline
   \text{(H9)} &t=A\beta/d,\quad d=\lfloor\beta^{1/8}/\ell\rfloor
                                        &w=o(d)\\
   \text{(H13)}&d=1,\quad t=\sqrt\beta\,\ell
                                        &w=o(\beta^{1/8}\ell^{-1/4}).
 \end{array}                                                       \tag{11}
\]
这里的报告即使连续给出，仍有上述结论。(H9) 用其原矩形格或同等横向密度的粗格，(H13) 可观测整个原周期。\(I=o(1)\) 同时给出总变差趋零和任意幅度一的局部轨道函数从记录及外场的预测增益趋零。它不限制原带所有分散局部函数的联合预测。

## 2　最小范数填面和白化坐标

以下一切链空间用无权计数和正交 Lie 坐标，\(\mathrm d\) 表格差分，勿与间距 \(d\) 混淆。在 \(B_w\) 上采用自由盒复形，令 \(V=\ker\mathrm d_0^*\) 为闭流空间，零延拓后仍是全格闭流。令 \(G\) 为 [SCORE §2](SCORE.md) 的全格标量 Green 算子，逐颜色及方向使用。闭流维数 \(m\le C w^4\)。选列矩阵 \(F=(j_1,\ldots,j_m)\) 使
\[
           \operatorname{im} F=V,\qquad F^*G F=I,\qquad \|F\|\le4.
\]
最后一式由标量 Laplace 谱上端 16。每个闭流有自由盒内的线性填面 \(b(j)\) 满足
\[
    \mathrm d^* b(j)=j,\qquad \|b(j)\|_2\le Cw\|j\|_2 .             \tag{12}
\]
取 \(b=\mathrm d L_1^{-1}\)，其中 \(L_1=\mathrm d_0\mathrm d_0^*+\mathrm d^*\mathrm d\)。按[自由盒 (159)](../bulk-box60/PROJECTION.md)，\(L_1\) 按方向解耦，沿边自身方向的最低本征值至少 \(c/w^2\)，另外三方向非负。\(L_1^{-1}\) 保持闭流空间，故 (12) 也在全格零延拓后成立。这样可对任意面表 \(z\) 用
\(\sum_i|\langle b(j_i),z\rangle|^2\le Cw^2\|z\|^2\)，避免把各个树闭路的面积上端再平方求和。

用盒心共同截断 \(\chi\)，在外层 \(D\) 的切片上置
\[
 H_i=\mathrm d^*(\chi G b(j_i)),\qquad x=F^*B .
\]
\(H_i\) 是 [SCORE (1)](SCORE.md) 中紧支方向的同一线性组合，在 \(B_w\) 上恰等于 \(G j_i\)。于是 \(F^*H=I\)。数值表 \(B\) 按
\(B=B_\perp+Hx\) 线性分解，\(F^*B_\perp=0\)，Jacobian 为常数。内部 \(k\) 和 \(B_\perp\) 留作额外条件信息时，\(\partial_{x_i}=D_{H_i}\)。由 (1) 与 (12)
\[
 E\tau\|x-\nabla_x\Phi\|^2
    \le Cw^2\sum_{p\subset B_w,i_{\rm col}} E\tau |R_{p,i_{\rm col}}|^2
    \le C w^6\epsilon^2 \ell^{C}.                                  \tag{13}
\]
此外对盒内每根原边 \(e\) 有
\[
      \sum_i |H_i(e)|^2\le C_G,\qquad
                    \|H|_{B_w}\|_{\rm HS}^2\le C w^4 .              \tag{14}
\]
这是在 \(G\) 内积中把单位边对正交列 \(j_i\) 作 Bessel 估计，单边 \(G(0)\) 有限。

## 3　沿直段的真实观测得分

给定真原场，只对附加噪声积分。仍记 \(\mathcal L=\sum_f(\langle Y_f,W_f\rangle-t|W_f|^2/2)\)。有
\[
 E_\xi\|\nabla_x\mathcal L\|^2=t\sum_{i,f}|D_{H_i}W_f|^2
 \ \le\ C t\epsilon^2
       \left[w(1+w/d)^3+\frac{d w^6}{n^2}\right]
                 \quad\text{在切片图内}.                           \tag{15}
\]
证明按差分乘积法则写 \(H_i=\chi G j_i+K_i\)，\(\chi\) 取边基点的值。\(K_i\) 在截断环上，每条边是面表 \(b(j_i)\) 对系数至多 \(Cn^{-3}\) 的向量的内积，有界格位移同价。由 (12)
\[
            \sum_i |K_i(e)|^2\le Cw^6 n^{-6},\qquad
            \sum_{i,e}|K_i(e)|^2\le Cw^6 n^{-2}.
\]
沿各段用长度至多 \(2d\) 和 Cauchy 即给 (15) 最后一项。以下所有一阶方向先提去 \(\epsilon\)。微分指数映射和两侧酉因子在每个位置给一个有界线性系数，允许它任意依赖真场。

对距盒心至多 \(8w\) 的近段部分，在一条长 \(b\) 的有序子段的每个输出坐标沿列 \(i\) 取平方和。由 Bessel 至多是这些系数组成的边表 \(v\) 的 \(\langle v,Gv\rangle\le Cb\)，因为 \(G\) 沿一维直线绝对可和。若一段跨区，可将系数在远区置零。在每条平行线上全部近段总长至多 \(Cw\)，这样的平行线至多 \(C(1+w/d)^3\) 条。

对远区单边 \(e\)，设 \(D_e\) 为它到中心的距离，则
\[
            \left(\sum_i|(Gj_i)(e)|^2\right)^{1/2}
                                \le C w^2(1+D_e)^{-3}.              \tag{16}
\]
逐方向和颜色取输出坐标。因每个闭流在该方向系数之和为零，允许从 \(G(e-\cdot)\) 减去它在盒心处的值，再乘上内盒等于一、外半宽 \(3w\) 处为零的截断。所得向量 \(v\) 满足 \(\|\nabla v\|^2\le C w^4(1+D_e)^{-6}\)。利用 \(G\) 度量的 Bessel 和 Fourier 对偶
\(\sum_i|\langle j_i,v\rangle|^2\le\langle v,G^{-1}v\rangle=\|\nabla v\|^2\)
即得。此处的 \(\nabla\) 是逐分量全格一阶差分。

到中心横距 \(\rho\) 的整条线上，远部 (16) 的和至多 \(C w^2/(w+\rho)^2\)。故同线上无重叠远子段的响应平方之和至多 \(C w^4/(w+\rho)^4\)。在三横维按间距 \(d\) 计数求和至多 \(C(1+w/d)^3\)。这也解释了为何在 (15) 中不能按所有穿过观测带的粗边总数计费。只涉及 \(D\) 内支撑，周期接缝处可将坐标原点移至盒心。近区、远区和截断环三项合并证明 (15)。

## 4　轨道的精确局部坐标

单独使用 \(x\) 只能读线性闭流。还须把原有序积的轨道变成该维数的精确函数。令 \(A^0=\epsilon B|_{B_w}\)，在自由盒取零均值 Lie 顶点表 \(\varphi\)，使
\[
 A'_e=\log(e^{\varphi_x}e^{A^0_e}e^{-\varphi_y})
       = A^0_e-(\mathrm d_0\varphi)_e+N_e(\varphi,A^0),\qquad
             \mathrm d_0^* A'=0 .
\]
指数小球对所有使用的变量一致。写 \(T^+=(\mathrm d_0^*\mathrm d_0)^+\)，取零均值逆。算子 \(T^+\mathrm d_0^*\) 到
\(\|\varphi\|_*=\max(w^{-1}\|\varphi\|_\infty,\|\mathrm d_0\varphi\|_\infty)\)
的上端为 \(C\log(2+w)\)。证明用[自由盒反射](../bulk-box60/PROJECTION.md)，顶点在两壁偶延拓，轴边奇延拓，一、二阶 Green 核分别由 \(CU_3,CU_4\) 支配。对各行求和给 \(Cw,C\log(2+w)\)。

以 \((\varphi_x,(\mathrm d_0\varphi)_e,A_e^0)\) 为局部变量，\(N\) 是光滑的二阶余项，且在后两变量同时为零时恒为零。因而
\[
 |N_e|\le C(|\varphi_x|+|\mathrm d_0\varphi|_e+|A_e^0|)
                             (|\mathrm d_0\varphi|_e+|A_e^0|).
\]
第一变量的导数只需最后一个括号，另两个导数用第一个括号。于是
\(\varphi=T^+\mathrm d_0^*(A^0+N)\)
在半径 \(C\epsilon\ell^4\) 的上述范数球内映至自身且收缩，收缩系数至多 \(Cw\epsilon\ell^5=o(1)\)。对盒内 \(B\) 取任意方向 \(b\)，利用正交投影 \(\mathrm d_0T^+\mathrm d_0^*\) 的二范数上界一及零均值 Poincaré
\(\|D\varphi\|_2\le Cw\|\mathrm d_0D\varphi\|_2\)，在导数方程中吸收 \(Cw\epsilon\ell^4\) 项，得
\[
 \|\mathrm d_0D_b\varphi\|_2\le C\epsilon\|b\|_2,\quad
 \|D_b N\|_2\le Cw\epsilon^2\ell^4\|b\|_2,\quad
                  \|N\|_\infty\le Cw\epsilon^2\ell^8 .
\]

令 \(z=F^*A'/\epsilon=x+u(x)\)，其余坐标固定。因为 \(A'\in V\)，由 \(z\) 可准确重建代表
\(\exp(\epsilon F(F^*F)^{-1}z)\) 的每条边，故有一个不依赖外场、框架及报告的轨道读出函数 \(\Pi_w(z)\)。这只要求代表决定原轨道，不要求不同选规得到相同的 \(z\)。由 (14)、\(\|F\|\le4\) 以及 \(F^*\mathrm d_0=0\)，
\[
          |u|^2+\|\nabla_x u\|_{\rm HS}^2
                            \le C w^6 \epsilon^2 \ell^{16}.         \tag{17}
\]
对给定 \(B_\perp\)，原图在 \(x\) 中为凸域。当 (17) 右端充分小时，\(x\mapsto z\) 在该域一一，微分偏离单位矩阵的算子范数至多 \(1/2\)。

## 5　条件信息与例外事件

加入独立均匀数，以 \(\tau\) 为成功概率生成一位 \(A_*\)。失败率 \(\delta=O(e^{-c\ell^2})\)。给 \(A_*=1,\omega,Y,k,B_\perp\)，\(x\) 的归一密度恰为
\(p(x)\propto\tau e^{-\Phi+\mathcal L}\)。
记 \(\gamma_m\) 为标准实高斯，\(\mathcal I(p)=E_p|\nabla\log p+x|^2\)。对上述条件律平均并乘成功概率，(13)、(15) 和 \(|\partial\tau|^2/\tau\) 的界给
\[
 (1-\delta)E[\mathcal I(p)\mid A_*=1]
 \le C\left[w^6\ell^{C_1}/\beta+(t/\beta)w(1+w/d)^3\right].         \tag{18}
\]
用到了 \(td\le C_0\beta\)，故 (15) 末项成本至多 \(C w^6/n^2\)，吸入第一项。切片、截断、微分均在单个图中处理，因此没有给任意条件后另立成功概率的假设。

标准高斯的对数 Sobolev 式给 \(D(p\Vert\gamma_m)\le\mathcal I(p)/2\)。简证是对 \(p/\gamma_m\) 用生成元 \(\Delta-x\cdot\nabla\) 的半群，熵下降率为相对 Fisher 信息，梯度交换及 Cauchy 使时刻 \(r\) 的信息至多为原值的 \(e^{-2r}\) 倍。积分到平衡即可。带零点的紧支密度以加常量并按高斯重归一近似。再用准确的换元式
\[
 D(\mathcal L_p(z)\Vert\gamma_m)=D(p\Vert\gamma_m)
   +E_p\left[\langle x,u\rangle+|u|^2/2-\log\det(I+\nabla u)\right].
\]
利用 \(|\log\det(I+M)-\operatorname{tr}M|\le C\|M\|_{\rm HS}^2\) 对 \(\|M\|\le1/2\) 成立（迹级数也适用于非对称矩阵），在一次项上分部积分得
\[
 E_p[\langle x,u\rangle-\operatorname{div}u]
                 =E_p\langle x+\nabla\log p,u\rangle .
\]
故右侧由 \(C\mathcal I(p)+C E_p(|u|^2+\|\nabla u\|_{\rm HS}^2)\) 支付。(17)–(18) 给出同一个上端。对固定的参考律 \(\nu_w=(\Pi_w)_\#\gamma_m\) 取数据处理、再丢弃 \(k,B_\perp\) 的额外条件，得
\[
 (1-\delta)\,E\!\left[
     D(\mathcal L(O_w\mid\omega,Y,A_*=1)\Vert\nu_w)
                             \mid A_*=1\right]
  \le C[w^6\ell^{C_1}/\beta+(t/\beta)w(1+w/d)^3].                   \tag{19}
\]

失败位的费用需要单独处理。把盒内原边记为 \(U_F\)，其余全部原边记为 \(V\)。参照律取真 \(V\) 边缘乘 \(U_F\) 的独立 Haar，再乘由 \(V\) 决定的记录核，后者把 \(U_F\) 暂设为单位阵。未给失败位前，真实联合密度相对该参照的对数上端为
\[
 C\beta |F|+
 C\sum_{f:\ {\rm 路径碰}\ F}(t+\sqrt t\,|\xi_f|).
\]
第一项来自给 \(V\) 的有限个原面，第二项是 Gaussian 漂移差。受影响的段数至多 \(C|F|\)。给失败后再付 \(\log(1/\delta)\)。参照律下 \(U_F\) 与 \((V,Y)\) 独立，故乘回 \(\delta\)，由 Cauchy 和以上多项式上端得
\(\delta I(O_w;\omega,Y\mid A_*=0)=O(\beta^{-\infty})\)。
(19) 支付成功时的条件互信息，另加二元位熵即为 (10)。

特别地，去掉全部记录后，(19) 和 Pinsker 还给出
\[
   \|\mathcal L(O_w)-\nu_w\|_{\rm TV}
                 \le C(w^6\ell^{C_1}/\beta)^{1/2}
                         +O(\beta^{-\infty}).                      \tag{20}
\]
\(\nu_w\) 是闭流协方差 \(G\) 经真实群指数及轨道映射得到的分布。这里没有将未截断的整张原格改成高斯，也没有断言带边界的条件相对熵逐边界一致。下文[检验](DETECT.md)只用 (20) 对单个指定盒作边缘比较。
