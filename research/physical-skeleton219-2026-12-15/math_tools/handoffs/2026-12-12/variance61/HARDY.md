# 以三维 Hardy 估计控制高模顶点速度

本页在 [ANISO](ANISO.md) 上用 [LIFT (58)–(60)](LIFT.md) 的八次矩好场。所需小量仅为
\(\varepsilon=m^2/\sqrt\beta\le c\)，\(\sigma=\varepsilon/\sqrt b\)，
\(L=\ell+b,\ \ell=\log(2m)\)。结论是对全部三个长周期在 \([m,2m]\)、任一 \(3\le n\le2m\)，有
\[
        \left|\log Z^{\rm raw}_\beta - N f_n^0\right|
                \le C_G\log(2+\beta),\qquad
           f_n^0=3a_G-\tfrac{3g}{2}\log\beta-g I_n .              \tag{64}
\]
与 [PRESSURE (43)](PRESSURE.md) 比较，本页扩大适用的辅助盒，保留同一对数误差。

## 1　先列不受临界行估计影响的部分

对 \(\|F(U)\|_2\le C_0\sigma\)，(9)、(30) 的证明只需
\(b^{1/2}\|F\|_2\) 小，原样成立。(7) 的二阶项 (8) 改为 \(C L\|F\|_2^2=O(\ell)\)，不再是小常数。令 \(J\) 如 (8)，在每一边方向的右端点坐标中，对 \(v=J w\) 有
\(\|v\|_4\le C b^{1/4}\|w\|_2\)，由标量第一式 (9) 和高模截断得到。因此
\[
       \|J E_U J\|_{\rm op}\le C\sqrt b\,\|F\|_2\le C'\varepsilon.
\]
迹仍为零，算子范数足够小，故行列式对数至多损失 \(C\ell\)，得到原 (7)。(6)、(29) 都没有曲率小量要求。

[CHART](CHART.md) 第 2 节的 \(W,E,E_0,E_1\) 仍在实际代表 \(B\) 上定义。取 \(Y\in E_0\)，有
\(\|C_B Y\|_2+\|A_B^*Y\|_2\le 2m^{-1}\|Y\|_2\)。由 (9) 得
\(\|Y\|_4\le C b^{1/4}m^{-1}\|Y\|_2\)。用 (2) 的二次型界，\(E_B\) 的贡献至多
\(C\varepsilon m^{-2}\|Y\|_2^2\)，故右端点坐标中四份标量协变 Laplace 的商至多 \(C m^{-2}\)，维数仍有统一上端。这里不使用 \(m^2\|F(B)\|_\infty\) 小。

将 (60) 代入 ANISO 第 3 节的速度方程。沿 \(e^{t z} B\) 的误差至多
\(C\|z\|_4^2\le C\varepsilon\sigma\)，高低模范围仍是 (32)。由 (12)、(30) 得
\[
 \begin{split}
     \mathcal D_B(Y)&\le C\sigma,\qquad
       \mathcal D_B(v)\le C\|v\|_{\rm h}\quad(v\in E_1),\\
 \mathcal D_B(w)&=\|C_B w\|_2+\|A_B^*w\|_2+m^{-1}\|w\|_2 .
 \end{split}                                                        \tag{65}
\]
这些上端在所有固定倍扩大球内有效。对 (15) 的 \(D_B-C_B\) 项改用
\(C\|F(B)\|_2\|v\|_\infty\le C\sigma\|v\|_{\rm h}\)。其余部分及 (14)、(16) 只需 (32)、(65)，按原各向异性版本成立，特别 \(L_U\) 的一般 \(2\to\infty\) 上端仍为 \(C\sqrt L\)。下文只对有乘积结构的输入改善此上端。

## 2　带短周期的离散 Hardy 和 Green 核

令 \(r(x,y)\) 是三个长轴上的最短周期距离的最大值，不计短轴。对任一顶点数组 \(v\) 及任一 \(x\)，有
\[
 \sum_y\frac{|v(y)|^2}{(1+r(x,y))^2}
             \le C(\|A_B v\|_2^2+m^{-2}\|v\|_2^2).                 \tag{66}
\]
不出现 \(b\)。逐短轴层处理标量 \(|v|\)。以 \(x\) 的长轴坐标为原点，将该层周期提升至 \(\mathbb Z^3\)，乘以在半径 \(2m\) 内为一、半径 \(4m\) 外为零、邻差至多 \(C/m\) 的截断。所得非负数组 \(u\) 的梯度平方和由右端相应层的量控制，因为每点只重复固定次，模长之差不超过协变差。将 \(u\) 作逐单位立方体的多线性插值为 \(u_0\)。有
\[
   \sum_z\frac{|u(z)|^2}{(1+|z|)^2}
       \le C\int_{\mathbb R^3}\frac{|u_0(t)|^2}{|t|^2}\,dt
       \le C'\int_{\mathbb R^3}|\nabla u_0|^2
       \le C''\sum_{z,i}|u(z+\hat i)-u(z)|^2 .
\]
第一式在每个正向单位盒的半边长子盒上用非负性给 \(u_0\ge u(z)/8\)。第二式由
\(\operatorname{div}(t/|t|^2)=|t|^{-2}\) 分部积分及 Cauchy 得到，原点取半径趋零的球边界项为零。最后一式用偏导是对应边差的凸组合。取各原点的最近周期像并对层求和即得 (66)。

对任一边数组 \(w\)，右端点坐标的各分量先用 (66)，再以 (2)、(9) 处理曲率项，得
\[
     \sup_x\sum_{e=(y,z)}\frac{|w_e|^2}{(1+r(x,y))^2}
                         \le C\mathcal D_B(w)^2 .                  \tag{67}
\]
因两端距离差至多一，分母中起点也可换终点。整个估计使用 \(B\) 的右端点坐标，权重只看位置和模长。

对任一实际连接 \(U\)，令 \(R_U=(\Delta_U+m^{-2})^{-1}\)。有
\[
  \|(R_U)_{xy}\|_{\rm op}\le\frac{C b}{(1+r(x,y))^2},\qquad
       \|R_U^2\|_{2\to\infty}\le C m^2\sqrt b .                    \tag{68}
\]
第一式可由停步游走核逐项控制。提出 \(16+m^{-2}\) 后对
\(P_U=I-\Delta_U/16\) 作非负几何级数，系数至多 \(C e^{-c j/m^2}\)。对 \(1\le j\le m^2\)，将 HODGE 第 2 节的无限格位移上端对全部周期像求和，得
\(C(j^{-2}+n^{-1}j^{-3/2}) e^{-c r(x,y)^2/j}\)。每个长轴求和只损失固定因子，短轴提供 \(C(1+\sqrt j/n)\)。对 \(j>m^2\) 用 \(C/N\)。求和后上端为
\[
      C[(1+r)^{-2}+n^{-1}(1+r)^{-1}+m^2/N]
                              \le C' b(1+r)^{-2}.
\]
第二式只需 \((R_U^4)_{xx}\) 的上端。相同级数多乘 \(C(1+j)^3\)，在对角求和得
\(C(m^4+m^5/n+m^8/N)\le C' b m^4\)。另外几何级数的行绝对和给
\(\|R_U\|_{\infty\to\infty}\le m^2\)。

## 3　在压缩逆中保留乘积

记 \(P_W\) 为固定高模顶点投影，\(P_0=I-P_W\)，\(G=G_U=A_U|_W\)，\(L_U=(G^*G)^{-1}\)。对任一顶点数组 \(f\)，定义 \(\phi=L_U P_W f\)，嵌回全顶点空间。有
\[
       \|\phi-R_U f\|_\infty\le C\sqrt b\,\|f\|_2 .                 \tag{69}
\]
事实上 \(\|\phi\|_2\le C m^2\|f\|_2,\ \|G\phi\|_2\le C m\|f\|_2\)。因
\(\|A_U|_{W^\perp}\|\le C/m\)，有
\(\Delta_U\phi=f+r_0\)，其中 \(r_0\in W^\perp,\ \|r_0\|_2\le C\|f\|_2\)。
在 \(B\) 的谱中 \(P_0\le e\,e^{-m^2\Delta_B}\)，由 ANISO 第 1 节的对角界，
\(\|P_0\|_{2\to\infty}\le C/\sqrt N\)。于是
\[
 \phi-R_U f=R_U r_0 + m^{-2}R_U^2(\Delta_U+m^{-2})\phi .
\]
第一项用 \(m^2/\sqrt N\le C\sqrt b\)，第二项用 (68)，即证 (69)。

令 \(X_Y=J_Y|_{E_1}\)。则对扩大球内的**所有** \(Y\) 及 \(v\in E_1\) 有
\[
 \boxed{\qquad
       \|G_U^\dagger X_Y v\|_\infty\le C\sqrt b\,\varepsilon
                                                    \|v\|_{\rm h}.
                \qquad}                                            \tag{70}
\]
展开为
\[
 G_U^\dagger X_Y v
      =G_U^\dagger(J_Y-I)v+ L_U P_W f,\qquad
                         f=(A_U-A_B)^*v .
\]
第一项由 (16)、(30) 的逆平方根行界和
\(\|Y\|_4\|v\|_4\le C\varepsilon\|v\|_{\rm h}\) 控制。第二项的输入满足
\(|f(z)|\le C\sum_{e:\,e\ {\rm 终止于}\ z}|Y_e||v_e|\)，故
\(\|f\|_2\le C\varepsilon\|v\|_{\rm h}\)。先用 (69) 分出全空间逆，后由 (68)、加权 Cauchy 和 (67) 得
\[
  \|R_U f\|_\infty
          \le C b\,\mathcal D_B(Y)\mathcal D_B(v)
          \le C b\sigma\|v\|_{\rm h}=C\sqrt b\,\varepsilon\|v\|_{\rm h}.
\]
这证明 (70)。一般输入的临界逆行范数仍可能随 \(\sqrt{\log m}\) 增长。

## 4　保留行列式商的对数余项

极小点和旋转仍用 [FIBRE (19)–(20)](FIBRE.md)。由 (70) 在 \(Y_*\) 上得到 (33) 所需的全部结论，尤其
\(\|\chi\|_\infty\le C\sqrt b\,\varepsilon\sigma=C\varepsilon^2\)。
因此 (34)–(37) 中涉及逆微分、(22)、(35) 及热积分的估计不变。需要单独复核 [JACOBIAN](JACOBIAN.md) 的两处行列式费用。

第一，(24) 的右端分别为 \(C\sigma\) 和 \(C\sqrt L\,\sigma\le C\sqrt\ell\)。第一组列的对数行列式上端只增加 \(C L\sigma^2\le C\ell\)。第二，照 ANISO 第 5 节估算 (25) 得
\[
  \|Z\|_{\mathfrak S_1}
      \le C(\|\chi\|_2+(1+\sqrt L\,\sigma)\|\eta\|_2)
      \le C'(\ell+u),\qquad
                     u=\|\chi\|_2^2+\|\eta\|_2^2 .
\]
不能将最后一个上端直接平方用于 Gram 展开。另对
\(Z=\mathcal R_\chi D_U A_U(B_\chi T-G_U^\dagger X_Y)K\)
的两部分使用 (70) 在 \(Y_*,Y\) 的行界，由 (3) 和 \(\|C_B K\|\le C\)，
\[
    \|Z\|_{\rm HS}\le C\|F\|_2\sqrt b\,\varepsilon\le C\varepsilon^2 .
\]
所以第三组列的上端
\(2\|Z\|_{\mathfrak S_1}+\|R_Y+Z\|_{\rm HS}^2+\nu\|P X K\|_{\rm HS}^2\)
至多 \(C(\ell+u)\)。合并第 1 节给出的 (7)，得到原 (23)，前因子 \((2m)^C\) 吸收所有对数余项。

最后 \(m^4/\beta=\varepsilon^2\) 可取得足够小，故 (37) 的吸收及 [LOWER](LOWER.md) 的概率截断均成立。在上端先保留 (59) 的指标，Taylor 四阶费用至多 \(C N/\beta\)，再用 (20) 的投影并放开指标。代表数、余纤维体积、低模积分及归一均如 (14)、(27) 所述，只付 \((2+\beta)^C\)。这完成 (64) 的上端。下端只要求 \(N/\beta\) 足够小及标量核界，故按 (38)–(40) 得到。

## 5　同一原转移上的加强

在 [PRESSURE](PRESSURE.md) 中同时更换
\[
 M=2\lfloor c_1\beta^{1/4}\rfloor,\qquad
       \zeta=\beta^{-3/4}\log(2+\beta)                              \tag{71}
\]
并令 \(m=M/2\)。取 \(c_1\) 充分小，用 (64) 代替 (43)，再沿原长轴依次延伸，得到 (41)–(47)，右端常数与各整数周期无关。特别对全部空间周期至少 \(M\)、任一整数 \(n\ge3\)，有
\[
  \left|\frac{S(n)}{V}-2gJ_n\right|\le C_G\beta^{-3/4}\log(2+\beta).
\]
(48) 的范围扩为 \(n\to\infty,\ n=o(\beta^{1/4}/\log(2+\beta)^{1/3})\)。
[EXCESS (50)](EXCESS.md) 的余项相应降为 \(C_G\beta^{-3/4}\log(2+\beta)\)。沿十月原族固定物理时距，裸迹上端仍乘 \(V\)，故还缺真实三个原圆增量的上控。

