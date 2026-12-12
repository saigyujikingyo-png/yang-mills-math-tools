# 任意外场下的两根 \(SU(2)\) 链接

考虑三球乘积上的条件律
\[
  d\rho\propto e^{F}dx\,dy,\qquad
  F=A\cdot x+B\cdot y+t\,x\cdot y,\qquad t\ge0,\quad A,B\in\mathbb R^4.
\]
两根相邻 Wilson 链接给定其他场后，经过固定的正交变换即有此式。反向取逆也是四元数正交变换。下面用三球圆度量的梯度。

**定理。** 对每个实光滑 \(f(x,y)\)，令 \(\mathcal I(f)=E_\rho(|\nabla_x f|^2+|\nabla_y f|^2)\)。有
\[
 \boxed{\operatorname{Var}_\rho f\le10^{22}\mathcal I(f).}            \tag{1}
\]
常数未优化，与全部三个参数无关。若
\(\min(|A|,|B|)\ge(3+\sigma)t,\ \sigma>0\)，则可把常数改为
\[
                           (2+\sigma t/2)^{-1}.                    \tag{2}
\]
不能在所有外场下把 (1) 换成 \(C/(1+t)\)。取 \(A=B=0,f=x_0+y_0\)，则 \(\operatorname{Var} f=(1+E x\cdot y)/2\ge1/2\)，\(\mathcal I(f)\le2\)。

## 1　倾斜单球

参数 \(u\) 的倾斜球 \(e^{u\cdot x}dx\) 的隙至少为 \(\lambda(r)=2+r/2\)，其中 \(r=|u|\)。在[第 52 轮第 5 节的角分解](../proof52/README.md)中，极角 \(v\)，\(z=\cos v\)，剩余二球的角动量为 \(l\)，生成元
\[
 D_l=\partial_v^2+(2\cot v-r\sin v)\partial_v-l(l+1)/\sin^2 v.
\]
取 \(g=\sin v\,\exp[-r\phi(z)]\)，\(c(z)=\phi'(z)=\alpha-z/10\)。则
\[
 D_1g/g=-3+(5c-1)rz-r c'(1-z^2)-c(1-c)r^2(1-z^2).
\]
对 \(l\ge1\) 取 \(\alpha=1/5\)。对 \(l=0\) 的非常数本征函数求导，导数满足 \(D_1-rz\) 的同值本征方程，取 \(\alpha=2/5\)。两种情形所得负生成元作用于 \(g\) 再除以 \(g\) 均至少
\[
 3+\tfrac12 rz^2+(.09r^2-.1r)(1-z^2)\ge 2+r/2.
\]
最后一步用 \((.3r-1)^2\ge0\)。以 \(g\) 乘商并分部积分，余项是商的导数平方，端点边界项为零，因为各待检分量在端点至少线性消失。紧球上光滑正密度有离散完备谱，结论成立。

由此也可直接证 (2)。设 \(L_x,L_y\) 为两坐标的条件生成元，\(L=L_x+L_y\)。原律积分下
\[
 E(L f)^2=\sum_i E(L_i f)^2+
      2E\|\nabla_x\nabla_y f\|^2-2tE\langle\nabla_x f,\nabla_y f\rangle .
\]
交叉项先对 \(x\) 分部积分，把 \(\nabla_x\) 与 \(L_y\) 交换，混合 Hessian 只来自 \(t x\cdot y\)，再对 \(y\) 分部积分即得。条件单球隙各至少 \(2+(1+\sigma/2)t\)，故右端至少 \((2+\sigma t/2)\mathcal I(f)\)。代入非零本征函数得 (2)。

## 2　边缘球的统一常数

先积去 \(x\)。把 \(y\) 投到含 \(A,B\) 的任一二维平面，得单位圆盘坐标 \(z\) 和余角 \(\theta\in S^1\)。三球 Haar 正好是均匀圆盘与均匀角的乘积。边缘 \(z\) 的密度
\[
     g(z)\propto e^{B\cdot z}\Phi(\sqrt{|A|^2+t^2+2tA\cdot z}),
     \qquad \Phi(s)=\int_{S^3}e^{sx_0}\,dx
\]
对数凹。事实上 \(\Phi'(s)/(s\Phi(s))=E_s(1-x_0^2)/3\)，由球面分部积分得出，且随 \(s\ge0\) 递减。因为 \(|x_0|\) 的密度由 \(\cosh(s|x_0|)\) 倾斜，较大参数与较小参数的比递增。这给 \(\log\Phi(\sqrt u)\) 的凹性。

对任一圆盘上的对数凹概率密度 \(g\) 有
\[
 \operatorname{Var}_g h\le2\pi^2
      \int (\nabla h)^T(I-zz^T)\nabla h\,g(z)\,dz.                \tag{3}
\]
令 \(z_s=(1-s)z+sz'\)，两端独立同律，\(v=z'-z\)。由
\(1-|z_s|^2\ge s(1-s)|v|^2\)，有
\(v^T(I-z_s z_s^T)^{-1}v\le1/[s(1-s)]\)。
此外 \(z_s\) 的密度至多 \(s^{-2s}(1-s)^{-2(1-s)}g\le4g\)。确实固定 \(w=z_s\)，用
\(g(z)g(z')\le g(w)g(z)^s g(z')^{1-s}\)，把 \(z'=(w-(1-s)z)/s\) 代入，用 Hölder 及雅可比 \(s^{-2}\)。沿弦积分，再以权 \(ds/\sqrt{s(1-s)}\) 作 Cauchy，取两点方差的一半得 (3)。

三球在 \((z,\theta)\) 坐标的梯度平方为
\((\nabla_z h)^T(I-zz^T)\nabla_z h+|\partial_\theta h|^2/(1-|z|^2)\)。
用圆周的 Poincaré 常数 1 和 (3) 估角平均，得到 \(y\) 边缘球的 Poincaré 常数至多 \(2\pi^2<20\)。

## 3　消去条件方向的奇点

写 \(\bar f(y)=E[f\mid y]\)，\(r=|A+t y|\)。求导时的协方差项用单球隙分别估 \(f\) 和任意单位线性坐标。取最大方向得到
\[
 |\nabla\bar f|^2
 \le 2E[|\nabla_y f|^2\mid y]+2t^2\lambda(r)^{-2}E[|\nabla_x f|^2\mid y]. \tag{4}
\]
当 \(t\le10^{10}\) 时，用全方差分解、第 2 节和 \(\lambda\ge2\) 即得 (1)。若 \(|A|\ge2t\)，则 \(r\ge t\)，同样足够。若 \(|B|\ge2t\) 则交换两变量。以下只需 \(t>10^{10}\) 且 \(|B|\le2t\)。

记 \(P_x=I-xx^T,\ P_y=I-yy^T\)，取四个向量场
\(V_i=(P_x e_i,P_y e_i/4)\)。用未加权的球面散度，分部积分给
\[
 0\le E\left|V_i h+(V_iF+\operatorname{div}V_i)h\right|^2
     =E|V_i h|^2-E[(V_i^2 F+V_i\operatorname{div} V_i)h^2].
\]
三球上 \(\Delta x_i=-3x_i\)，且 \(\operatorname{tr}(P_xP_y)=2+(x\cdot y)^2\)，故
\[
 \begin{split}
 \sum_i V_i^2 F
  &=-3x\cdot(A+t y)-\tfrac3{16}y\cdot(B+t x)
                    +\tfrac t2\operatorname{tr}(P_xP_y)
     \ \ge\ t/4\quad\text{在 }r/t\le1/16,\\
 \sum_i V_i\operatorname{div} V_i&=-153/16,\qquad
 \sum_i |V_i h|^2\le\tfrac{17}{16}(|\nabla_x h|^2+|\nabla_y h|^2).
 \end{split}
\]
第一式的下端是 \(1-3/16-9/16=1/4\)。取 \(r/t\le1/32\) 等于 1、\(r/t\ge1/16\) 等于 0 的分段线性截断 \(\psi(y)\)，梯度至多 32。将 \(\psi h\) 代入上述不等式，记 \(B_0=\{r/t\le1/32\}\)，得
\[
 E[1_{B_0}h^2]\le\frac{17}{t}\{\mathcal I(h)+1024Eh^2\}.           \tag{5}
\]

取另一截断 \(\phi(y)\)，在 \(r/t\le1/64\) 等于 0，\(r/t\ge1/32\) 等于 1，梯度至多 64。令 \(h=f-c\)，选 \(c=E[\phi f]/E\phi\)。分母为正，因为边缘满支撑且 \(\max_y r/t\ge1\)。用单球条件方差、\(E[\phi\bar h]=0\)、第 2 节和 (4) 得
\[
 \begin{split}
 Eh^2&\le E[1_{B_0}h^2]+\tfrac12\mathcal I(f)+E[\phi^2\bar h^2]\\
 &\le 163841 E[1_{B_0}h^2]+(1/2+20\cdot65536)\mathcal I(f).
 \end{split}
\]
用到 \(\phi\) 的支撑上 \(t/\lambda(r)\le128\)。代 (5) 后 \(Eh^2\) 的回收系数小于 \(0.29\)，即证 (1)。分段线性截断可在一阶 Sobolev 范数下逼近。

## 4　原双缝上的用途

以空间面共边关系给空间链接着色，准确地说，两条不同链接同属一张面时颜色不同。最大度为 12，故 13 色够用。两缝时间距离充分大时可共用颜色。固定一色，给定除该色所有 \(X,Y\) 原空间边外的全场，包含跨缝时间键。该色双边条件律独立，各有本文的形式，\(t=\beta\)，\(A,B\) 是其余五条 staple 的加权和，搬运框架时只是正交变换。按 \(|A|,|B|\ge4\beta\) 与否分成两组 \(G,B\)。分组仅依赖冻结场。分别只重抽其中一组，记所得平均条件方差为 \(D_{c,G},D_{c,B}\)。对 \(p(w)\) 张量化 (1)–(2)，并用每对的两球梯度平方至多为 \(2|\nabla_w p|^2\)，得到
\[
 \mathcal H(p):=\sum_c[D_{c,G}(p)+\beta^{-1} D_{c,B}(p)]
          \le\frac{2\cdot10^{22}}{\beta}\,D(p).                  \tag{6}
\]
这里 \(D(p)\) 用[主稿](FULL.md)中未缩放的单边梯度。若能在规定多项式上证明
\(\mathcal H(p)\ge c a(\operatorname{Var}p-\eta M(p)^2)\)，即可得到双缝静态目标。

各向同性下，坏对的平衡平均比例为 \(O(e^{-\beta/10})\)。若五张相邻面的半迹都至少 \(4/5\)，则在该边方向的场投影至少 \(4\beta\)。对两端最多十张面用[原场单面指数矩](../../../../scalar/plaquette_spreading.md)和并界即可。此比例不能直接推为整层无坏对，也没有从 (6) 得到 \(\mathcal H\) 的下界。
