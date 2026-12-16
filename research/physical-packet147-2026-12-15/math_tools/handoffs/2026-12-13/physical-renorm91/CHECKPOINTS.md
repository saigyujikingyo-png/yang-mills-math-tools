# 反例、常数和限序核验

## 1　相邻尺度的漂移界不能推出定比位移

只看 RG/History 第 223–240 行中的标量部分。取 \(J_0=1\)，\(J_i=\max(1,\lfloor\log\log(i+3)\rfloor)\)，\(L_i=2J_{i+1}+1\)，\(d_0=1,d_{i+1}=d_iL_i\)，\(b_i=\bar\beta+c\log d_i\)，\(c>0\)。令 \(e_0=0\)，
\[
       e_{i+1}-e_i=\min(c/8,1/4)\,J_{i+1}^{-2}\log L_i .
\]
则 \(e_i\to\infty\)，因 \(J_i\) 至多按双对数增长。增量趋零，且 \(e_i/\log d_i\to0\)，由去掉有限首段后的加权平均。三张标量表
\[
        \beta_i=b_i,\qquad \beta_i'=b_i+e_i,\qquad
        \beta_i''=b_i+\sin e_i
\]
均可对所有 \(N\ge i,p\) 取同一数。它们满足共同低端、\([3/4,5/4]\) 相对带、逐阶段漂移上端 \(J_{i+1}^{-2}\log L_i\) 和 Running 的一致量词。可取 \(\bar\beta\) 充分大。由于增量趋零，\(e_i\) 首次越过 \(2\pi n+\pi/2\) 及 \(2\pi n+3\pi/2\) 时误差均趋零。故同一格距上的差既可发散，也可有界而不收敛。

这些标量表没有配套的 Wilson 推前和核，不能反驳真实热表结论。它们指出 [SCALING §2](SCALING.md) 中排除逃逸和排除非零周期各自承担的任务。单次改动末倍率也不能直接套用原 Selected，因为 path_shared 只比较同一 \(N,m\) 的不同原周期。

## 2　全变差与对角限制

设 \(x,y\in\mathbb R/\mathbb Z\) 用概率 Haar，\(0<\delta<1/2\)。取连续密度
\[
  p_\delta(x,y)=
      \frac{1-(1-\operatorname{dist}(x,y)/\delta)_+}{1-\delta}.
\]
两边缘均为概率 Haar，且 \(\|p_\delta-1\|_1\le 2\delta/(1-\delta)\)。但 \(\int p_\delta(y,y)^{1/2}dy=0\)，极限密度 1 的相应读数为 1。取与常数密度的 \(\delta\) 权混合还能让每个密度严格正，差异依旧。故 [DIAGONAL](DIAGONAL.md) 对单轴所用的逐点读数，不能靠上一矩形的全变差结论再次使用。[COMPRESSION (E9)–(E12)](COMPRESSION.md) 改用具有受控对偶范数的路径检验。

## 3　三维 Lie 代数的第二种积分

按 [SHAPE (A2)](SHAPE.md)，\(D=3,\lambda=|[e_1,e_2]|\)。写 \(Y\) 为 \(3\times4\) 实阵，\(YY^\top\) 的特征值为 \(w_1>w_2>w_3>0\)。重根或降秩的矩阵为零测集。由向量积公式，
\[
  C(Y)^2=\lambda^2\sum_{i<j}w_iw_j .
\]
在只依赖特征值的函数下，Lebesgue 测度为 \(4\pi^6\prod_{i<j}(w_i-w_j)\,dw\)。可在奇异值对角阵微分左右正交作用。第 \(i,j\) 对的两个旋转坐标给行列式绝对值 \(w_i-w_j\)，末列旋转给 \(\prod_i\sqrt{w_i}\)。将三个奇异值换为平方后只剩一个常数。用 \(e^{-\operatorname{tr}(YY^\top)}\) 的总积分 \(\pi^6\) 定常数。设 \(u=w_1-w_2,v=w_2-w_3,w=w_3\)，余积分为
\[
           \int_{(0,\infty)^3} uv(u+v)e^{-u-2v-3w}\,du\,dv\,dw
                 =1/4 .
\]

可将单位球改为 \(w_1\le1\)，因为两域夹在两个固定半径球之间，径向缩放不改变对数首项。\(w_1\le\epsilon\) 只给 \(O(\epsilon^6)\)。余段取 \(t=w_1,\ w_2=\epsilon^2 x/t,\ w_3=\epsilon^2 z/t\)。除 \(4\pi^6\) 后所得积分为
\[
 \epsilon^6\int_\epsilon^1\frac{dt}{t}
  \int_{0<z<x<(t/\epsilon)^2}
  (1-q x)(1-q z)(x-z)
       e^{-\lambda^2(x+z+q xz)/2}\,dx\,dz,\qquad q=(\epsilon/t)^2 .
\]
内积分由 \(q=0\) 的被积函数支配，且 \(t/\epsilon\to\infty\) 时趋于
\[
      \int_{x>z>0}(x-z)e^{-\lambda^2(x+z)/2}\,dx\,dz
                                  =4/\lambda^6 .
\]
按 \(dt/t\) 取平均得 \(I_3=16\pi^6/\lambda^6\)，与球面法相符。

## 4　表示和群的检验

十月 Gauge/Colors 第 41–76、179–184 行以 \(-\operatorname{Re}\operatorname{tr}(XY)/\mathrm{repDim}\) 归一，\(c_G=11 C_A/(24\pi^2)\)。标准二维表示的 \(SU(2)\) 取正交颜色 \(i\sigma_j\)，有 \(\lambda=2,\ C_A=8,\ c_G=11/(3\pi^2)\)。用
\(\bigl(\begin{smallmatrix}a&b\\-\bar b&\bar a\end{smallmatrix}\bigr)\)
参数化，度量为 \(|a|^2+|b|^2=1\) 上单位三球的诱导度量。故 \(\mathrm{vol}G=2\pi^2,\ \Xi_G=16/(2\pi^2)\)，
\[
              e^{\Lambda_{SU(2)}}=
                   \frac{(11/3)^{3/2}}{2^{9/2}\pi^{7/2}} .
\]

若只把同一群的颜色度量乘 \(\alpha^2\)，正交基中的括号系数除以 \(\alpha\)。故 \(c_G\) 乘 \(\alpha^{-2}\)，\(I_D\) 乘 \(\alpha^{2D}\)，\(\Xi_G\) 乘 \(\alpha^{-D}\)，三项在 (A2) 常数中完全抵消。紧单 Lie 代数上任意两个正定不变度量只差这样的倍数，因相对正自伴阵的每个特征空间都是理想。这只检验主项常数，不能据此断言不同 Wilson 表示下整张非渐近热表相同。

若对具有有限中心的连通群取商 \(G\to G/Z\)，其中 \(Z\) 为中心子群，保留局部颜色度量。连通时 \(\ker\operatorname{Ad}\) 就是中心，且商群的该核为原核除以 \(Z\)。分子乘 \(|Z|^{-4}\)，群体积乘 \(|Z|^{-1}\)，故 \(e^{\Lambda_G}\) 乘 \(|Z|^{-3}\)。若以直积加入有限群 \(F\)，主项常数另乘 \(\#\operatorname{Comm}_4(F)/|F|\)。对第三方检验，这个整数正是 \(F\) 上同时共轭的交换三元组轨道数。前三个元素固定后，第四个可取其稳定子的任一元素，逐轨道求和即证。

## 5　过渡极限的反向检验

按 [UNIFORM (T9)](UNIFORM.md)，有限横向倍率同时取 \((\gamma L(t))^{1/3}\) 时，三根倍率全趋无穷而归一对数迹主项仍多出 \(1/\gamma\)。这排除了把一根无限轴的公式未经零模修正用于全部有限矩形。这里 \(L(t)\) 是小盒四个谐分量的对数，不是第 \(i\) 步的细化因子。
