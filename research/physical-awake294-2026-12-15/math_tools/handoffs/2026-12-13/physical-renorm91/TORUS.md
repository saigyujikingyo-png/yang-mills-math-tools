# 短格树行列式的精确主项

沿用 [WIRING](WIRING.md) 的重复函数 \(r_m\) 与长短格，全部量在原 \(m\) 层。写
\[
   n=n_m,\quad T=n/k,\quad V=n^4,\quad W=n^3T,\quad
   y=2+\log b_m,\quad \epsilon=\beta_m^{-1/2}\asymp h^{-1/2}.
\]
任意固定 \(C>0\) 有 \(y^C\log n=o(T)\) 和 \(n^C=o(\epsilon^{-1})\)。
令 \(D=\dim G\)，在短格取
\(\mathcal E=\{\max_f q(U_f)\le\epsilon n^5\}\)。
本页证明
\[
 \boxed{\quad
 \log\int_{\mathcal E} r_m(U)\,dU
       \le (D\pi^2/45+o(1))\,k^3+O(\log h).
 \quad}                                                            \tag{I6}
\]
一致于 \(N\ge j(h)\)。不要求短形状本身有任何独立 RG 表。

## 1　消去长格体积项

长格去掉真空标量后积分为 \(Z\)，见 [HOLONOMY](HOLONOMY.md)。则
\[
        r_m(U)= Z^{-1/k}
            [e^{-\mathcal A(U^{[k]})}\mathcal G(U^{[k]})]^{1/k}.
\]
在 \(\mathcal E\) 上无旗且所有槽均开启。由 (H3) 之前的预算，其余项在整个长格上只付 \(o(1)\)。直接项与平方行项在重复场上除 \(k\) 后恰是短格上的同一公式。带符号方向先将起点重标为 \(s x\)，把方向变换移到字上，再按第四轴折叠。即使某条路径多次绕回，读取仍与短格逐步走字相同。这一步只需显式路径部分的平移结构。

对短格用 [DET §1–3](DET.md) 的无绕回树和四根原点轴圈，\(T\) 在本页只表示短时间格数。非树非圈边数为 \(3W-3\)。[HOLONOMY (H4)、(H5)](HOLONOMY.md) 同样成立，因矩形填充和树路长度只需上界 \(n\)。四个近交换伴随阵可由 DET §5 取到交换酉近似。误差至多 \(O((\epsilon n^7)^{1/8})\)，故指数中的误差仍为 \(o(1)\)。颜色扭角写作 \(\theta^a\in[-\pi,\pi]^4,\ 1\le a\le D\)。扭角可依赖四条根圈，以下仅需逐根圈一致估计。

沿用 [SLICE §4](SLICE.md) 的每色符号
\[
 \begin{split}
   a(p)&=d(p)^\dagger M(p)d(p)+D_\nabla(p)D_\nabla(p)^\dagger,\\
   \Delta(p)&=\sum_i |e^{\mathrm i p_i}-1|^2,\qquad
   f(p)=\log\Delta(p)-\tfrac12\log\det a(p).
 \end{split}
\]
\(M\) 为同一层同一组行数据，满足 (L4)。用 \(\int f\) 表示在四维频率环上按归一 Haar 的积分。定义
\[
 \Sigma_{n,T}^{\theta}(f)=
 \sum_{(j,l)\ne(0,0)}
 f\left(\frac{2\pi j+\theta_s}{n},\frac{2\pi l+\theta_4}{T}\right),
 \qquad j\in(\mathbb Z/n)^3,\quad l\in\mathbb Z/T.
\]
无论扭角是否为零，总是去掉同一编号。其余频率的距离下界 \(\pi/n\) 仍成立，因 \(T\le n\)。DET (3) 用树与四根圈的秩估计未用等边，原证明连同实部比较给
\[
        -\tfrac12\log\det\operatorname{Re}K_U
             =\sum_{a=1}^D \Sigma_{n,T}^{\theta^a}(f)+O(\log(ny)).
\]
对固定根圈，完成仿射平方并丢去最小值，扩大至全部非树非圈欧氏空间积分。对四圈用概率 Haar 和一致上端。设
\(c_0=\log j_0+(D/2)\log(2\pi\epsilon^2)\)，则得
\[
 \log\int_{\mathcal E}r_m
 \le -k^{-1}\log Z+(3W-3)c_0+
                D\sup_{\theta}\Sigma_{n,T}^{\theta}(f)+O(\log(ny)).
                                                                    \tag{I7}
\]
另一方面 [HOLONOMY (H7)](HOLONOMY.md) 和同一秩估计给
\[
          \log Z\ \ge\ (3V-3)c_0+DV\int f-O(\log h).
\]
这里长格 \(\Sigma_{n,n}^{0}(f)=V\int f+O(\log n)\)，可用 SLICE §4 的去常数截断证明，也由下两节以 \(k=1\) 的有界热和直接得到。由 \(W=V/k\)，\(c_0=O(\log h)\)，只余
\(D\sup_\theta [\Sigma_{n,T}^{\theta}(f)-W\int f]+O(\log h)\)。

## 2　行数据对主项的影响

写
\[
 f(p)=-\log\Delta(p)+R(p),\qquad
 R(p)=-\tfrac12\log\det\left[I+
             \Delta(p)^{-1}d(p)^\dagger(M(p)-I)d(p)\right].
\]
\(a(p)\) 是四维边方向的矩阵，故上式中 \(-\log\Delta\) 的系数为一。记 \(\rho=|p|_{\mathbb T^4}\)。由 \(M(0)=I\)、导数与逆阵界，
\[
       |\partial^q R|\le C y^C \rho^{1-q}\qquad(0\le q\le5).
\]
零阶可沿 \(I\) 到 \(a/\Delta\) 的线段积分，高阶用
\(\partial^q[\Delta^{-1}d^\dagger(M-I)d]=O(y^C\rho^{1-q})\)
和逆矩阵至多 \(y^C\)。

以平滑径向因子截去 \(\rho\le 3\pi/T\)，在 \(\rho\ge4\pi/T\) 恢复。被改动的至多 \(Ck^3\) 个模及被改动的连续积分乘 \(W\)，合计至多 \(C y^C k^3/T\)。截断函数的五阶导 \(L^1\) 至多 \(Cy^C(1+\log T)\)。按 DET §4 的 Fourier 绝对求和，所有非零格倍频各以 \(T|l|\) 为长度下界，故
\[
  |\Sigma_{n,T}^{\theta}(R)-W\textstyle\int R|
    \le C y^C k^3/T+C W T^{-5}y^C(1+\log T)=o(k^3).              \tag{I8}
\]
在等边 \(T=n\) 时同一误差是 \(o(1)\)。

## 3　自由热和

写
\[
  p_j=(2\pi j+\theta_s)/n,\quad
  \omega(p)=2\operatorname{arsinh}(\sqrt{\Delta_s(p)}/2),\qquad
  \Delta_s(p)=\sum_{i=1}^3|e^{\mathrm i p_i}-1|^2 .
\]
于是 \(\Delta(p,u)=2(\cosh\omega(p)-\cos u)\)。分解单位根可得
\[
 \prod_{l=0}^{T-1}\Delta(p,(2\pi l+\theta_4)/T)
   =2(\cosh(T\omega(p))-\cos\theta_4)
   =e^{T\omega(p)}|1-e^{-T\omega(p)+\mathrm i\theta_4}|^2.
\]
同样 \(\int \log\Delta(p,u)\,du/(2\pi)=\omega(p)\)，由对数幂级数并在零点取可积极限。对 \(j=0\) 需去掉 \(l=0\)。相应乘积是
\[
       \frac{\cosh(T\omega)-\cos\theta_4}
            {\cosh\omega-\cos(\theta_4/T)}
                  \asymp T^2 ,
\]
因为 \(T\omega(p_0)\le C/k\)，分子分母分别可比于 \((T\omega)^2+\theta_4^2\) 和
\(\omega^2+(\theta_4/T)^2\)，精确零点用连续延拓。故该项绝对对数费用 \(O(\log n)\)，不随小扭角恶化。

三维真空和满足
\[
       \left|\sum_j\omega(p_j)-n^3\int\omega\right|
                             \le C(1+\log n)/n .
\]
在半径 \(O(1/n)\) 截去尖点只损失 \(O(1/n)\)。因四阶导绝对值至多 \(C|p|^{-3}\)，截断后 \(L^1\) 至多 \(C(1+\log n)\)，三维分部积分四次即可。结合时间乘积并对每个 \(j\ne0\) 用
\(|1-e^{-z+\mathrm i\theta_4}|\ge1-e^{-z}\)，有
\[
 \Sigma_{n,T}^{\theta}(-\log\Delta)+W\int\log\Delta
     \le O(\log n)+
            2\sum_{j\ne0}-\log(1-e^{-T\omega(p_j)}).               \tag{I9}
\]
在 \(T=n,\theta=0\) 时右边热和有界，且对时间扭角的上估为等号。

最后 \(k\to\infty,\ T\to\infty\)。取 \(j\) 的居中代表，\(j\ne0\) 时 \(T\omega(p_j)\ge c |j|/k\)。对 \(\alpha\le |j|/k\le\Lambda\)，\(T\omega(p_j)=2\pi|j|/k+o(1)\) 一致于扭角。低端按整壳计数，除 \(k^3\) 后的贡献至多 \(C\alpha^3(1+|\log\alpha|)+o(1)\)，高端至多 \(C(1+\Lambda)^2e^{-c\Lambda}\)。所以 (I9) 的热和除 \(k^3\) 后趋于
\[
       2\int_{\mathbb R^3}-\log(1-e^{-2\pi|v|})\,dv
              =\frac{2}{\pi^2}\sum_{r=1}^\infty r^{-4}
              =\frac{\pi^2}{45}.
\]
同一系数也可由 [BOSON §5](BOSON.md) 的实模式计数得到。合并 (I7)–(I9) 证 (I6)，其中 \(O(\log n)\) 已并入 \(O(\log h)\)。

## 4　不需要主图分析的反向估计

在相同的长短格上，事实上有
\[
      \log\int_{\mathcal E}r_m
           = (D\pi^2/45+o(1))\,k^3+O(\log h),
                      \qquad k\to\infty .                         \tag{J6}
\]
下面补充下端，供 [DIAGONAL](DIAGONAL.md) 使用。

长格分母用 (H3)、(H6) 及第 1 节的等边求和，
\(\log Z\le (3V-3)c_0+DV\int f+O(\log h)\)。
对短格分子取根圈 \(q(H_i)\le\sqrt\epsilon\,n^{-20}\)，四球的对数体积至少为 \(-C\log h\)。扭转直接换成恒等。短格在非树非圈坐标上用协方差 \(\epsilon^2 K_I^{-1}\) 的中心实高斯。记 \(B=d E_S\) 为无扭转的树上面差分，\(K_I=B^\dagger M B\)。由 \(M\ge y^{-C}I\)，
\[
               \mathbb E\|B Z_{\rm edge}\|^2
                                     \le C\epsilon^2 n^4 y^C .
\]
故 \(\|B Z_{\rm edge}\|\le\epsilon n^3\) 的高斯概率趋于一。树上 Poincaré 给 \(\|Z_{\rm edge}\|\le C\epsilon n^7\)。背景面距一至多 \(C\epsilon n^{-40}\)，真实面一阶项与 \(B Z_{\rm edge}\) 之差至多 \(O(\sqrt\epsilon n^{-20}\|Z_{\rm edge}\|)\)，余项 \(O(\|Z_{\rm edge}\|^2)\)。所以这一域的每张面均满足 \(\mathcal E\)。背景面在全部行中的费用及交叉项至多
\(C\epsilon^{-2}y^C\epsilon n^{-38}(\epsilon n^{-38}+\epsilon n^3)=o(1)\)。
其余字与 Haar 的误差仍由 (H5) 的推导控制，全部损失只是固定 \(n\) 多项式乘 \(\epsilon\) 的正幂。故
\[
        \log\int_{\mathcal E}r_m
       \ \ge\ D[\Sigma_{n,T}^0(f)-W\textstyle\int f]-O(\log h).
\]
在零扭角 (I9) 的热和给双向估计，(I8) 同样适用。即证 (J6)。本页仅用 (L4) 的符号性质，其直接来源是 RG/PathActions 第 158–185 行和 [HOLONOMY §4](HOLONOMY.md) 的字长矩，无须调用 SLICE 的全图归一结论。

