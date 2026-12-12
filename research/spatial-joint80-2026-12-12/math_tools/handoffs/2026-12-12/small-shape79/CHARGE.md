# 真实环面真空与电通量的四次修正

保持 [TORUS (1375)–(1383)](TORUS.md)。记 \(\lambda_{\xi,0}\) 为原转移在平坦平移特征 \(\xi\) 上的最大本征值，所用特征区间的首值均为正且简单。因 (1375) 是严格正的连续核，全空间首值 \(\lambda_{0,0}\) 位于零特征，亦为 Gauss 物理首值。这里严格正指逐点核值。用常数特征上的正首函数和自伴性，或用绝对值使 Rayleigh 商增大，均可得全空间首值单重且在平移下不变。

令 \(Z\) 是 \(\mathfrak t\) 内积下单位高斯。定义
\[
 \begin{split}
 u_i&=\frac1V\sum_{p'\ne0}
       \left(1-\frac{\lambda_i(p')}{\lambda(p')}\right)
         \sqrt{\frac{\lambda(p')}{4+\lambda(p')}},\\
 p_*&=\mathbb E P_4(Z),\qquad M_*=\mathbb E\nabla^2 P_4(Z) .
 \end{split}                                                       \tag{1384}
\]
则
\[
 \boxed{\quad
    \log\frac{\lambda_{0,0}}{\Lambda_T}
        =h^2 V p_*\sum_i\big((1-u_i)^2+u_i^2-1\big)+O_*(h^4).
 \quad}                                                            \tag{1385}
\]
对任意固定 \(C_0<\infty\)，一致于 \(\xi\in\Gamma_K^*\) 且 \(h|\xi|\le C_0\)，有
\[
 \boxed{\begin{split}
 -\log\frac{\lambda_{\xi,0}}{\lambda_{0,0}}
   ={}&\frac{h^2}2|\xi|^2+
       \frac{h^4}2\sum_{e=(x,i)}(1-u_i)
                     \langle \xi_e,M_*\xi_e\rangle\\
     &\ -h^6\sum_e P_4(\xi_e)+O_*(h^6|\xi|^2).
 \end{split}}                                                      \tag{1386}
\]
这里特意保留了 \(h^6\) 项，因为在本窗口的上端它可达 \(O(h^2)\)。对固定或缓增通量，前两项已经更精确地分开主阶和下一阶。原 Wilson 环面表示如有权重 \(\nu_a\in\Gamma^*\)，价格
\(p(q)=\sum_a c_a(1-\cos\langle\nu_a,q\rangle)\)，其中 \(c_a>0,\ \sum_a c_a\nu_a\otimes\nu_a=I\)，则
\[
 P_4(q)=\tfrac1{24}\sum_a c_a\langle\nu_a,q\rangle^4,\quad
 p_*=\tfrac18\sum_a c_a|\nu_a|^4,\quad
 M_*=\tfrac12\sum_a c_a|\nu_a|^2\nu_a\otimes\nu_a .
\]
因权重张满，\(M_*\) 严格正。公式无需假设它是标量。

## 1　真空中的磁面和电步协方差

用 (1382) 的归一正首函数 \(\psi\)。令实随机变量 \(x,y\in N\) 的联合密度为
\(\psi(x)B_2(x,y)\psi(y)/\Lambda_T\)。
另外取独立 \(v\sim\gamma_{h,K}\)，并置
\[
      q=(y-x+v)/h,\qquad F=dx/h .
\]
二者均为中心高斯。下面只需逐根边、逐面的边缘协方差，保持其他坐标间的一切相关性。对 \(d^*d\) 的正模 \(s\)，(1382) 后的计算给
\[
 \mathbb E(x_s/h)^2=\frac1{2\sinh\omega(\lambda_s)},\qquad
 \mathbb E((y_s-x_s)/h)^2
       =\frac{1-e^{-\omega(\lambda_s)}}{\sinh\omega(\lambda_s)}
       =1-\sqrt{\frac{\lambda_s}{4+\lambda_s}} .
\]
电步在 \(K\) 上补回单位方差。用 (1376) 的 Fourier 投影，
\[
 \boxed{\qquad
   \operatorname{Cov}(q_{x,i})=(1-u_i)I_{\mathfrak t},\qquad
   \operatorname{Cov}(F_{x,ij})=u_k I_{\mathfrak t}
             \quad(\{i,j,k\}=\{1,2,3\}) .
 \qquad}                                                           \tag{1387}
\]
电项中每个非零动量的横向投影第 \(i\) 对角为 \(1-\lambda_i/\lambda\)。磁项中该动量行的模平方为 \(\lambda_i+\lambda_j\)，它消去纵向分量，除以
\(2\sinh\omega(\lambda)=\sqrt{\lambda(4+\lambda)}\) 正给 \(u_k\) 的求和项。字母 \(x\) 作下标时只表示边或面的起点。

## 2　端点截断下的微扰

以下都在 (1381) 的 \(L^2(N)\) 上。该核自伴，因为 \(a_h\) 实偶且 \(x,y\) 交换时可同时令 \(v\mapsto-v\)。由第 4 节的逐核界及 (1380)，
\[
    \|{\cal B}_0-B_2\|\le \Lambda_T O_*(h^2),\qquad
    \operatorname{gap}(B_2)\ge c\Lambda_T/L .
\]
故 \({\cal B}_0\) 的实归一正首函数 \(\psi_0\) 可取
\(\|\psi_0-\psi\|=O_*(h^2)\)，首值和其次谱的差至少 \(c'\Lambda_T/L\)。这些扰动结论只用如下初等估计。若自伴算子首值 \(\lambda\) 单重，谱隙 \(g>0\)，首态 \(f\)，加自伴 \(D\) 且 \(\|D\|<g/4\)，则首态与 \(f\) 的正交部分至多 \(2\|D\|/g\)，新首值为
\(\lambda+\langle f,D f\rangle+O(\|D\|^2/g)\)。前者由投影本征方程，后者由再与 \(f\) 配对得出。算子可有零扩张。

计算 \(\langle\psi,{\cal B}_0\psi\rangle/\Lambda_T\)。在 (1381) 的端点和电步截断内，有
\[
 \begin{split}
 c_h&=1-E h^2 p_*+O_*(h^4),\\
 a_h(hq)&=1+h^2\sum_e P_4(q_e)+O_*(h^4),\\
 \frac{M(x)}{M_2(x)}&=1+\frac{h^2}2\sum_f P_4((dx)_f/h)+O_*(h^4)
                    \qquad(x\in\Omega).
 \end{split}                                                       \tag{1388}
\]
第一式由单边归一高斯积分，另两式由 \(\|q\|,\|dx/h\|\le R_*\) 的一致余项。取期望时可在各个保留的多项式项中撤去截断，损失 \(O(h^\infty)\)。确实 \(q,dx/h,dy/h\) 的高斯协方差算子范数各不超过常数，维数至多 \(CV\)，故对应尾概率至多 \(e^{-cR_*^2+CV}\)，多项式矩仅有多项式代价。因此 (1387) 的电步、两端各半的磁面、单步归一分别给出 (1385) 的三项。上一段扰动和 (1380) 保证取真实首值、取对数后精度仍为 \(O_*(h^4)\)。

## 3　先把公共真空核减掉

置 \(a=a_\xi=e^{-h^2|\xi|^2/2}\) 及 \(D_\xi={\cal B}_\xi-a{\cal B}_0\)。用 \(v\) 的 Gaussian Fourier 恒等式，(1381) 积分部分之差可精确写成
\[
  \int_K \big(e^{\mathrm i\langle\xi,v\rangle}-a\big)
                  \big(a_h(y-x+v)-1\big)d\gamma_{h,K}(v) .
                                                                    \tag{1389}
\]
由 \(\|a_h-1\|_\infty=O_*(h^2)\)，
\(\mathbb E|\sin\langle\xi,v\rangle|\le h|\xi|\)，
\(\mathbb E|\cos\langle\xi,v\rangle-a|\le h^2|\xi|^2\)，和 \(B_2\) 逐核支配，可得
\[
   \|D_\xi\|\le\Lambda_T O_*(h^3|\xi|),\qquad
   \|\operatorname{Re}D_\xi\|\le \Lambda_T O_*(h^4|\xi|^2).
                                                                    \tag{1390}
\]
此处实部指逐核实部。核的虚部为实反对称核，在任一实向量处的二次型精确为零。

\(a\ge e^{-C_0^2/2}\)，故上段扰动估计可用于 \(a{\cal B}_0\)。二阶余项至多 \(\Lambda_T O_*(h^6|\xi|^2)\)。一阶实部可将 \(\psi_0\) 换成 \(\psi\)，由 (1390) 亦在同一余项内。再将两端 \(M\) 和 \(c_h\) 换成主角二次版本，仍按实部逐核界。由 (1388)，(1389) 的第二因子可换成 \(h^2\sum_e P_4(q_e)\)。球内的四次余量仍乘 \(h^2|\xi|^2\)，球外只需对 \(\psi\) 用上一节的高斯尾。对非零 \(\xi\)，(1376) 前的 \(c/L\) 下端足以吸收所有 \(O(h^\infty)\)，零特征恒等。因此
\[
  \frac{\lambda_{\xi,0}-a\lambda_{0,0}}{\Lambda_T}
   = h^2\operatorname{Re}\mathbb E
         \left[(e^{\mathrm i\langle\xi,v\rangle}-a)
                              \sum_e P_4(q_e)\right]
                                  + O_*(h^6|\xi|^2).
                                                                    \tag{1391}
\]
这里保留的是同一 \(v\) 和 \(q\)，绝不能当作两份独立高斯。

对固定 \(x,y\)，乘相位后 Gaussian 多项式均值等于 \(a\) 倍把 \(v/h\) 平移 \(\mathrm i h\xi\) 后的均值。只需对线性指数的矩母函数有限次微分。于是 (1391) 中每根边给出
\[
 \operatorname{Re}\mathbb E
        [(e^{\mathrm i\langle\xi,v\rangle}-a)P_4(q_e)]
      =a\left[-\frac{h^2}2(1-u_i)\langle\xi_e,M_*\xi_e\rangle
                                         +h^4 P_4(\xi_e)\right].
\]
这里 \(\xi\in K\)，所以 \(P_K\xi=\xi\)，四次 Taylor 正好终止。除 \(a\lambda_{0,0}\) 后，(1385) 的零通量误差只贡献 \(O_*(h^6|\xi|^2)\)。取对数时的二次代价
\(O_*(h^8|\xi|^4)\) 由 \(h|\xi|\le C_0\) 吸收。得到 (1386)。

## 4　物理第一格隙

固定 \(\mathfrak t,\Gamma\)。令
\[
   \xi_{\min}^2=\frac{\min_i L_i^2}{V}
                     \min_{0\ne\ell\in\Gamma^*}|\ell|^2 .
\]
由 (1383)，\(h|\xi|>1\) 的块有固定相对损失，所有其余块的第二及以后谱值均至少损失 \(c/L\)。故 Gauss 空间中第一格隙由 (1377) 的非零通量首支给出，且
\[
       -\log\frac{\lambda_{\rm next}}{\lambda_{0,0}}
          =\frac{h^2}2\xi_{\min}^2+O_*(h^4\xi_{\min}^2).
                                                                    \tag{1392}
\]
更精细地，先在最短轴上选一份最短对偶向量，其余轴取零，所得有限候选集合记为 \({\cal M}\)。任一其他非零向量的模平方比最短者大至少相对 \(c/L^2\)，因为格固定且两不同整数轴长的平方差至少一。由 (1386) 在 \(h|\xi|\le1\) 有一致相对误差 \(O_*(h^2)\)，故真最小值必在 \({\cal M}\) 内。这样 (1392) 的下一项就是对该集合取
\(h^4\sum_e(1-u_i)\langle\xi_e,M_*\xi_e\rangle/2\)
的最小值，余项 \(O_*(h^6\xi_{\min}^2)\)。多个方向若此项相同，未在这里断言更高阶的精确重数。

(1392) 是真实环面电通量的低能谱。若 \(T\) 与简单群还要作有限中心商，独立的 \(\ell_i\) 须与简单群特征满足同一个下降条件。下页 [VACUUM](VACUUM.md) 只对全部群的首值作两侧比较，不据此把 (1392) 当作中心商的第一格隙。
