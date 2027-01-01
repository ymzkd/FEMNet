# FEMNet

有限要素法(FEM)による構造解析ライブラリ。C++で実装され、SWIGを通じてPythonとC#から利用可能。

## 機能

### 対応要素
- **Truss要素** - 軸力のみを伝達する2節点要素
- **Beam要素** - 曲げ・せん断・ねじりを考慮した2節点梁要素
- **ComplexBeam要素** - 端部剛性を考慮した梁要素
- **TriPlane要素** - 三角形平面応力要素
- **QuadPlane要素** - 四角形平面応力要素
- **TriPlate要素** - 三角形板要素（曲げ）
- **QuadPlate要素** - 四角形板要素（曲げ）

### 解析機能
- **線形静的解析** (`FELinearStaticOp`)
- **固有値解析** (`FEVibrationAnalysis`)
- **座屈解析** (`FEBucklingAnalysis`)
- **動的解析** (`FEDynamic`)
- **応答スペクトル解析** (`ResponseSpectrumMethod`)

## 依存関係

- CMake 3.25+
- C++17対応コンパイラ
- Eigen3 3.4+
- Spectra
- SWIG 4.0+
- Intel MKL (オプション、高速化)
- CUDA Toolkit 12.x + cuSPARSE/cuBLAS (オプション、GPU疎行列ソルバー)

## 疎行列ソルバー

剛性方程式の求解に以下のソルバーを利用できます。

| ソルバー | 種別 | 環境 | 適した規模 |
|----------|------|------|-----------|
| Eigen SimplicialLLT | 直接法 | CPU | 小〜中規模 |
| MKL PardisoLLT | 直接法 | CPU (MKL検出時に自動選択) | 小〜中規模 |
| CUDA PCG (IC0前処理) | 反復法 | GPU (`USE_CUDA=ON` で有効) | 大規模 (10万DOF〜) |

CUDAソルバーは`USE_CUDA=ON`でビルドした場合に自動的に使用されます。CUDA環境がない場合やオプション未指定時はEigen/MKLが使用され、動作に影響はありません。

## ビルド

### C++ライブラリ（サンプルアプリ）

```bash
mkdir build && cd build
cmake ..
cmake --build .
```

### CUDA GPUソルバーを有効にする場合

CUDA Toolkit 12.x がインストールされた環境で、Ninjaジェネレータを使用してビルドします。Visual Studio Developer Command Prompt 内で実行してください。

```bash
cmake -G Ninja -B build -DUSE_CUDA=ON -DCMAKE_CUDA_COMPILER="%CUDACXX%"
cmake --build build
```

前提条件:
- 環境変数 `CUDACXX` に nvcc のパスを設定（例: `C:\Program Files\NVIDIA GPU Computing Toolkit\CUDA\v12.8\bin\nvcc.exe`）
- VS 2026 + CUDA 12.x の `--allow-unsupported-compiler` は CMakeLists.txt で自動付与されるため手動指定は不要

### C#バインディング

```bash
mkdir build-csharp && cd build-csharp
cmake .. -DBUILD_CSHARP=ON
cmake --build . {--config Release}
```

生成されるファイル:
- `fem.dll` - ネイティブライブラリ
- `*.cs` - C#ラッパークラス

### Pythonバインディング

```bash
mkdir build-python && cd build-python
cmake .. -DBUILD_PYTHON=ON -DBUILD_CSHARP=OFF
cmake --build .
```

ビルド後、`python/femnet/`ディレクトリに以下が生成されます:
- `_femnet.pyd` (Windows) / `_femnet.so` (Linux/Mac) - ネイティブ拡張
- `_femnet.py` - SWIGが生成したPythonラッパー

## Pythonパッケージのインストール

### 開発モード（editable install）

```bash
cd python
pip install -e .
```

ソースコードを編集しながら開発する場合に便利です。

### 通常インストール

```bash
cd python
pip install .
```

## 使い方

### Python

```python
from femnet import *

# モデル作成
model = FEModel()

# 節点追加
model.AddNode(0, 0.0, 0.0, 0.0)
model.AddNode(1, 1000.0, 0.0, 0.0)
model.AddNode(2, 2000.0, 0.0, 0.0)

# 境界条件（固定）
model.GetNode(0).Fix.FixAll()

# 材料追加（E=205GPa, ν=0.3）
model.AddMaterial(205e3, 0.3)

# 断面追加（A, Iy, Iz, K）
model.AddSection(1000.0, 8333.0, 833333.0, 100.0)

# 梁要素追加
model.add_beam_element(0, 0, 1, 0, 0, 0.0)  # id, n1, n2, sec_id, mat_id, beta
model.add_beam_element(1, 1, 2, 0, 0, 0.0)

# 荷重設定
loads = VectorLoad()
loads.append(NodeLoad(2, 0, -1000, 0))  # node_id, Px, Py, Pz

# 線形静的解析
solver = FELinearStaticOp(model, loads)
solver.Compute()

if solver.Computed():
    # 変位取得
    displacements = solver.GetDisplacements()
    for i, disp in enumerate(displacements):
        print(f"Node {i}: Dx={disp.Dx():.6f}, Dy={disp.Dy():.6f}")

    # 反力取得
    reactions = solver.GetReactForces()
    for react in reactions:
        print(f"Reaction at node {react.id}: Py={react.Py():.2f} N")

    # 要素応力取得
    stress = solver.GetBeamStress(0, 0.5)  # 要素ID, 位置(0-1)
    print(f"Bending moment Mz: {stress.Mz:.2f} N-mm")
```

## Linuxビルド検証（Docker）

```bash
docker build -t femnet-linux-test .
```

成功すればC++サンプルアプリのビルド・実行、Pythonバインディングのビルド、全Pythonサンプルの実行が通ったことを意味します。

デバッグ用にコンテナに入る場合:

```bash
docker run -it --rm femnet-linux-test /bin/bash
```

### C#

```csharp
using FEMNet;

// モデル作成
var model = new FEModel();

// 節点追加
model.AddNode(0, 0.0, 0.0, 0.0);
model.AddNode(1, 1000.0, 0.0, 0.0);
model.AddNode(2, 2000.0, 0.0, 0.0);

// 境界条件
model.GetNode(0).Fix.FixAll();

// 材料・断面追加
model.AddMaterial(205e3, 0.3);
model.AddSection(1000.0, 8333.0, 833333.0, 100.0);

// 梁要素追加
model.add_beam_element(0, 0, 1, 0, 0, 0.0);
model.add_beam_element(1, 1, 2, 0, 0, 0.0);

// 荷重設定
var loads = new VectorLoad();
loads.Add(new NodeLoad(2, 0, -1000, 0));

// 解析実行
var solver = new FELinearStaticOp(model, loads);
solver.Compute();

if (solver.Computed())
{
    var displacements = solver.GetDisplacements();
    foreach (var (disp, i) in displacements.Select((d, i) => (d, i)))
    {
        Console.WriteLine($"Node {i}: Dy = {disp.Dy():F6} mm");
    }
}
```


### 面・板要素の局所剛性係数

材料や厚さを共用したまま、選択した要素だけ応答を変える。要素の既存の局所軸（既存の `beta` を含む）に対する無次元の倍率で、応力値そのものではない。

| 対象 | 係数型と成分 |
| --- | --- |
| TriPlaneElement / QuadPlaneElement | `MembraneStiffnessFactors`: Fxx, Fyy, Fxy（膜） |
| TriPlateElement (DKT) / QuadPlateElement (DKQ) | `PlateStiffnessFactors`: 上記3成分と Mxx, Myy, Mxy（曲げ・ねじり） |

全成分の既定値は1。有限の正の値のみ（ゼロ解放は対象外）。Fxyは面内せん断、Mxyは板のねじり。横せん断変形成分 Vxx/Vyy はこの要素の独立な剛性ではないため設けていない。

```cpp
PlateStiffnessFactors factors;
factors.Fxx = 0.25;
factors.Mxy = 0.6;
plate.SetStiffnessFactors(factors);
model.add_element(plate);
```

```csharp
var factors = new PlateStiffnessFactors { Fxx = 0.25, Mxy = 0.6 };
plate.SetStiffnessFactors(factors);
model.add_element(plate);
```

`SetStiffnessFactors` は要素を直接変更する。`add_element` は要素をコピーするので、通常は追加前に設定する。追加後に元の要素を変更しても、モデルには反映されない。モデルが保持する要素を直接編集した場合は解析を再実行する。全節点を登録してから要素を生成する。

膜・曲げそれぞれの構成行列 D に、S = diag(√r₁, √r₂, √r₃) を用いて D′ = S D S を適用する。対角項は rᵢ倍、連成項は √(rᵢrⱼ) 倍。剛性と応力回復が同じ D′ を使う。板要素のドリリング剛性の係数 γ には Fxy を掛け、補正後の面内せん断剛性に比例させる（他の係数にはよらない）。質量・自重は不変。要素は必要な倍率だけを直接保持し、係数用のヒープ確保や平方根のキャッシュは持たない。全て1なら元の経路を使い、平方根・追加の行列積は行わない。

保存・読込: 係数が全て1なら従来の V3 のまま。変更要素がある場合のみ V4 にその要素の係数を保存する。旧モデル(V2/V3)の係数は全て1として読み込む。V4は旧版リーダでは開けない。C++ ABI が変わるためネイティブライブラリとバインディングは同じソースから再ビルドする。

検証: `stiffness_factors_test`（全4形式のパッチ試験、荷重制御変位、保存再解析）、`modelio_test`（型別の保存・読込）、`csharp/FemNetTest.csproj`（C#から荷重制御変位と連成応力）。
