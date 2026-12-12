# 第 62 轮　从原热圆递推到接近平方根的紫外压力

固定正维紧矩阵 Lie 群 \(G\) 和给定忠实酉表示，取各向同性 Wilson 作用、概率 Haar 和完整 Gauss 投影。沿原格只改普通周期和所选热轴。以下是解析推导与有限复算，未作形式化验证。使用的原件版本和转移约定见[第 56 轮来源](../charge-pressure56/SOURCES.md)。

## 1　结果

\(g=\dim G\)，\(\beta\) 为裸耦合，\(h=\log(2+\beta)\)，\(V=X_1X_2X_3\) 为空间格点数。\(T\) 为原正转移除以最大本征值，\(S(n)=\log\operatorname{Tr}T^n\)，\(S_2(n)=2S(n)-S(2n)\)。下文 \(n\) 一律用格步计。

* [BOOTSTRAP (92)–(96)](BOOTSTRAP.md) 取 \(m_*\) 为不超过 \(c_G\sqrt\beta\,h^{-7/2}\) 的最大二次幂。对充分大的 \(\beta\)、全部空间周期至少 \(2m_*\)，所有 \(n\ge m_*\) 有
\[
              0\le S(n)\le S_2(n)
                   \le C_G V\beta^{-3/2}h^{23/2}.
\]
  对全部 \(n\ge3\) 另有 \(S_2(n)/V\le C_G(h n^{-3}+\beta^{-3/2}h^{23/2})\)。对主稿的普通四圆量，\(L=R/a_{\rm lat}\ge2m_*\)、\(R\ge2\)、\(m_*\le t/a_{\rm lat}\le L/2\) 时，同格给 \(\mathcal B_R(t)\le C_G L^3\beta^{-3/2}h^{23/2}\)。
* [THIN (105)–(106)](THIN.md) 在同一尺寸条件下，对于任意固定 \(0<\delta<1/2\)，若 \(n\to\infty,\ n\le\beta^{1/2-\delta}\)，则
\[
         \frac{n^3}{V}S(n)\longrightarrow\frac{g\pi^2}{45},
                \qquad
         \frac{n^3}{V}S_2(n)\longrightarrow\frac{g\pi^2}{24}.
\]
  [HORIZON (107)](HORIZON.md) 给相同格距下三圆和四圆的短距系数。对照[第 61 轮 (71)](../variance61/HARDY.md)，热步数可取 \(\lfloor\beta^\alpha\rfloor\) 的固定幂范围从 \(0<\alpha<1/4\) 扩大到 \(0<\alpha<1/2\)。
* [SHAPE (91)](SHAPE.md) 是普通辅助环面的共同展开。对 \(m\) 为充分大的二次幂、\(m\le m_*\)，且四条偶周期在 \([m,2m]\) 内时，
\[
  \log Z^{\rm raw}_\beta=N\left(3a_G-\tfrac{3g}{2}\log\beta
                       -g I_\infty+\frac{c_G^{(1)}}{\beta}\right)
                         +O_G(\log(2+\beta)).
\]
  \(N\) 是四维格点数。\(a_G\) 由单位元 Haar 密度决定，\(I_\infty\) 是普通四维标量 Laplace 符号的对数积分，\(c_G^{(1)}\) 是 [WICK 第 1 节](WICK.md) 的无限格绝对收敛收缩。它们在两个不同时间圆上相同。逐个舍掉 \(N/\beta\) 修正会损失上述尺度。

**物理边界。** 沿十月先细化的顺序 \(\beta\asymp\log(1/a_{\rm lat})\)，这里的渐近式仍有 \(t=n a_{\rm lat}\to0\)。固定物理 \(R\) 时，四圆上端含 \((R/a_{\rm lat})^3\) 的费用，仍发散。没有证明[主稿 (24)–(26)](../relative-pressure61/PRESSURE.md) 所需的物理上端或正质量隙。[HORIZON (108)–(110)](HORIZON.md) 的额外状态检验保留上述辅助压力和原边观测，却使固定物理三圆曲率发散。它改变了完整状态空间，不是原 Wilson 模型的反例。

## 2　最短复核路线

建议先读 [AUDIT](AUDIT.md) 的替换表，再从 [BOOTSTRAP](BOOTSTRAP.md) 反查所需步骤。

| 环节 | 具体稿件 |
|---|---|
| 保留真实热权，尾和转平稳可逆链，重建另一轴的真实长圆 | [RESOLVENT (53)–(62)](RESOLVENT.md) |
| 逐层框架细分，原面不独立也能均匀选规范 | [MULTISCALE (63)–(68)](MULTISCALE.md)、[RECT 第 3 节](RECT.md) |
| 有扭曲角的高低分解、Gram、余面积、固定根单射 | [FOURIER (8)–(16)](FOURIER.md)、[GAUGE (17)–(22)](GAUGE.md)、[VOLUME (23)–(30)](VOLUME.md) |
| 插值律的凸性、三次项的导数矩、奇次余项 | [STEIN (32)–(36)](STEIN.md)、[MOMENTS (69)–(76)](MOMENTS.md)、[TAYLOR (77)–(81)](TAYLOR.md)、[PARITY (82)–(87)](PARITY.md) |
| 首阶形状修正、同一主项和 \(m/4\) 递推 | [WICK (41)–(45)](WICK.md)、[SHAPE (88)–(91)](SHAPE.md)、[BOOTSTRAP (92)–(96)](BOOTSTRAP.md) |
| 近交换四元组、短时间轴和真实首值 | [ATLAS (97)–(99)](ATLAS.md)、[THIN (100)–(106)](THIN.md) |
| 三圆增量、四圆量与反向检验 | [HORIZON (107)–(110)](HORIZON.md) |

另有只用单面指数矩和条件反射的独立较短证明，见 [RECT (1)–(7)](RECT.md) 经 (8)–(45) 到 [PRESSURE (46)–(52)](PRESSURE.md)。该版达到 \(\beta^{2/7}\) 除以对数幂，先不使用平稳链递推或两次分部积分。

## 3　复算

在本目录运行

    python3 -B check.py

需要 Python 3、NumPy、SciPy，固定随机种子，不联网。脚本核对本地链接、编号连续性以及 [AUDIT 第 4 节](AUDIT.md) 所列有限算例，不能代替全群和全体积证明。跨目录引用按当前研究工作区的相对路径读取。

