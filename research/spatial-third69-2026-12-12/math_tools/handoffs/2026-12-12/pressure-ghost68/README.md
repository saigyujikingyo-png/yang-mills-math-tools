# 第 68 轮　规范行列式、固定形状配分与完整低能窗

## 高模部分

本稿处理 [原 Wilson 高模的变量替换](../spatial-pressure68/OUTPUT.md) 中的体积项。固定扭转图和紧连通矩阵群，四条偶周期都在 \([m,2m]\)，\(N\asymp m^4\) 计四维点数，\(\tau=\beta^{-1/2}\)，\(\beta^{1/4}\le m\le c_0\sqrt\beta\)。常值背景允许不平坦，取 \(m\max_i|b_i|\le d_a\)，其中 \(d_a\) 为该图的固定小半径。

1. [SQUARE (1)–(6)](SQUARE.md) 证明 \(\mathbb E\|L_1(Z)^2\|_{\rm HS}^2\le C N\)。在 Wick 平均前保留两个规范微分的相乘顺序，使四维壳总额可和。由此一次压住四阶以上的全部迹。
2. [GHOST (7)](GHOST.md) 取真实高模标准 Gaussian \(\xi\)，\(T=\xi+\tau v(\xi)\)，\(Z=R\xi\)，\(Y=Rv\)。速度为扭转平移等变二次映射，\(Y\) 每坐标有一致固定阶矩。在该文的截断 \(w\) 下，原相对对数行列式含 Haar 项，剥去二次主部后满足
\[
 |E_\gamma w B_J|+E_\gamma w\|\nabla_\xi B_J\|^2\le C N\tau^4,\qquad
       B_J=j_b(\tau RT)-\tau^2 J_{b,2}(Z).
\]
   这项上端在 \(m\asymp c_0\sqrt\beta\) 已有界。实际常值末列与简化方阵的区别见第 4 节。截断权自身的导数和速度映射的行列式另计。
3. [WARD (8a)–(12a)](WARD.md) 证明
\[
  \mathfrak W_b(B)=J_{b,2}(B)
       -\tfrac12 E\partial_B^2 V_{b,4}(Z)
       +\tfrac12\operatorname{Var}(\partial_B V_{b,3}(Z)),\quad
 \|\widehat{\mathfrak W}_b(p)\|\le C(\kappa_p+m^{-1}) .
\]
   因此 \(\|R^*\mathfrak W_bR\|_{\rm HS}^2\le C N\)。这是 [WICK (6)–(7)](../spatial-pressure68/WICK.md) 中的空间核输入。两个三次顶点若有一阶差落在外部方向上，先在全格分部移到内部两条线，再用零频消去。
4. [ORDER](ORDER.md) 给出两个反向检验。即使是独立标量乘子，奇异值四次矩也可以比矩阵平方后的 Hilbert–Schmidt 范数平方多一个对数。若漏去去除常值模的条件，不变三次式的梯度二次矩还会多出一次收缩。

## 原配分、真空与计数

以下另取 \(m\to\infty,\ m=o(\sqrt\beta)\)，四条偶周期在任意固定 \([c m,Cm]\) 内。常数 \(c,C\) 先于格极限固定。\(d\) 是群的实维数，\(N\) 是四维体积。

* [CONSTANT (C1)–(C3)](CONSTANT.md) 求四矩阵积分的首项。每个三维简单因子严格贡献一份 \(\log\beta\)，其余简单因子为有限正积分。任何真中心化子图都在 \(\beta\) 次幂或 \(\log\beta\) 次幂上严格低一阶。
* [CENTRE (C4)–(C6)](CENTRE.md) 对全部中心缝一次换元，计入不连通分支、固定根和各轴长度。由此 [SHAPE (C7)](SHAPE.md) 得
\[
 \log Z_\beta^{\rm raw}=N f_\beta^\circ-d\log\det{}'\Delta_l+
                  \tfrac d2\log N+H_\beta+C_G+o_{c,C}(1).
\]
  \(H_\beta=(d/2+\dim Z(\mathfrak g))\log\beta+u_{\mathfrak g}\log\log\beta\)，\(u_{\mathfrak g}\) 计三维简单因子。\(C_G\) 与长宽比无关。
* [VACUUM (C10)–(C14)](VACUUM.md) 用 [INTERCEPT (B1)](../spatial-pressure68/INTERCEPT.md) 的长轴首值信息识别真空斜率。对固定 \(K>0\)、三空间比 \(a_i=L_i/m\)，原转移的归一对数热迹为
\[
 S(Km)=H_\beta+C_G+\tfrac d2\log\frac{\prod_i a_i}{K^3}
       -2d\sum_{q\in\mathbb Z^3\setminus\{0\}}
            \log(1-e^{-2\pi K |q/a|})+o(1).
\]
* [SPECTRUM (C15)–(C17)](SPECTRUM.md) 对真空归一能量乘 \(m\) 后的计数测度取极限，给出全部固定窗和方差。低于第一动量阈值，计数除以 \(\exp(H_\beta+C_G)\) 的极限正比于窗宽的 \(3d/2\) 次幂。
* [AUDIT](AUDIT.md) 记录对主稿高频输出、试分布和固定角图的复核。[来源和复算](SOURCES.md) 记录本地版本及标准库检查。

这些长度在指定裸轨迹上的物理尺度趋于零。对固定物理盒的谱隙还不能用这里的低窗极限直接判断。
