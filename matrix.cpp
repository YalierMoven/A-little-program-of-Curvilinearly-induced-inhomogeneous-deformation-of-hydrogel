#include "matrix.h"
#include <iostream>
#include<fstream>
#include<vector>

Matrix::Matrix()
{
	M = 1;
	N = 1;
	X.clear();
	X.resize(M * N, 0);
}

Matrix::Matrix(std::vector<double>buff, unsigned int m, unsigned int n)
{
	X.clear();
	X = buff;
	M = m;
	N = n;
}
//类定义一

Matrix::Matrix(unsigned int m, unsigned int n, double value)
{
	M = m;
	N = n;
	X.clear();
	X.resize(M * N, value);
}
//类定义二

Matrix::Matrix(unsigned int m, unsigned int n)
{
	M = m;
	N = n;
	X.clear();
	X.resize(M * N, 0);

	unsigned int i = 0;
	unsigned int p = 0;

	if (m < n)
	{
		p = m;
	}
	else
	{
		p = n;
	}
	while (i < p)
	{
		X[i * N + i] = 1;
		i = i++;
	}
}
//默认类定义为对角线为1的矩阵

void Matrix::change(unsigned int i, unsigned int j, double value)
{
	X[i * N + j] = value;
}
//修改矩阵元素i，j的值为value

unsigned int Matrix::mSize()const
{
	return M;
}
//访问行数

unsigned int Matrix::nSize()const
{
	return N;
}
//访问列数

double Matrix::getValue(unsigned int i, unsigned int j)const
{
	return X[i * N + j];
}
//访问矩阵元素i，j的值

std::vector<double>Matrix::getVector()
{
	return X;
}
//访问Matrix类的矩阵元素值

void printMatrix(Matrix& A)//输出矩阵
{
	using namespace std;
	unsigned int M = A.mSize();
	unsigned int N = A.nSize();
	unsigned int i = 0;
	unsigned int j = 0;
	while (i < M)
	{
		j = 0;
		while (j < N)
		{
			cout << A.getValue(i, j) << "  ";
			j = j++;
		}
		cout << endl;
		i = i++;
	}
	cout << endl;
}
//debug，打印矩阵

void printMatrixCsv(Matrix& A, std::ofstream& outfile)
{
	using namespace std;
	unsigned int M = A.mSize();
	unsigned int N = A.nSize();
	unsigned int i = 0;
	unsigned int j = 0;
	while (i < M)
	{
		j = 0;
		while (j < N)
		{
			outfile << A.getValue(i, j) << ",";
			j = j++;
		}
		outfile << endl;
		i = i++;
	}
	outfile << endl;
}
//以CSV文件输出矩阵

void printVector(std::vector<double>& P, unsigned int M, unsigned int N)
{
	using namespace std;

	unsigned int i = 0;
	unsigned int j = 0;
	while (i < M)
	{
		j = 0;
		while (j < N)
		{
			cout << P[i * N + j] << "  ";
			j = j++;
		}
		cout << endl;
		i = i++;
	}
	cout << endl;
}
//debug，打印向量

double det(Matrix& A)
{
	using namespace std;

	const unsigned int M = A.mSize();
	const unsigned int N = A.nSize();

	vector<double>P = A.getVector();
	double det = 1;
	double r = 0;

	unsigned int i = 0;
	unsigned int j = 0;
	unsigned int k = 0;
	unsigned int m = 0;
	unsigned int n = 0;

	if (M != N)//检测是否为方阵，否则输出警告
	{
		det = 1 / (det - det);
	}

	i = 0, j = 0, k = 0, m = 0, n = 0;
	while (k < M)
	{
		if (P[k * N + k] == 0)
		{
			m = k + 1;
			while (m < M)
			{
				if (P[m * N + k] != 0)
				{
					n = 0;
					while (n < N)
					{
						P[k * N + n] = P[k * N + n] + P[m * N + n];
						n = n++;
					}
				}
				m = m++;
			}
		}
		if (P[k * N + k] == 0)
		{
			det = 0;
			k = M;
		}
		else
		{
			i = k + 1;
			while (i < M)
			{
				j = 0;
				r = P[i * N + k] / P[k * N + k];
				while (j < M)
				{
					P[i * N + j] = P[i * N + j] - r * P[k * N + j];
					j = j++;
				}
				i = i++;
			}
		}
		k = k++;
	}

	i = 0, j = 0, k = 0;
	if (det != 0)
	{
		while (i < M)
		{
			det = det * P[i * N + i];
			i = i++;
		}
	}

	return det;
}
//矩阵行列式

Matrix slaveMatrix(Matrix& A, unsigned int i, unsigned int j)
{
	using namespace std;

	const unsigned int M = A.mSize();
	const unsigned int N = A.nSize();

	Matrix C(A.getVector(), M, N);

	unsigned int k = 0;
	while (k < M)
	{
		C.change(i, k, 0);
		C.change(k, j, 0);
		k = k++;
	}
	C.change(i, j, 1);

	return C;
}
//刚度阵施加约束

double aMatrix(Matrix& A, unsigned int i, unsigned int j)
{
	double a = 0;
	Matrix C = slaveMatrix(A, i, j);
	a = det(C);
	return a;
}
//余子式

Matrix cofactorMatrix(Matrix& A)
{
	const unsigned int M = A.mSize();
	const unsigned int N = A.nSize();

	Matrix C(A.getVector(), M, N);

	unsigned int i = 0;
	unsigned int j = 0;

	while (i < M)
	{
		j = 0;
		while (j < M)
		{
			C.change(i, j, aMatrix(A, j, i));
			j = j++;
		}
		i = i++;
	}

	return C;
}
//伴随阵

Matrix inverseMatrix(Matrix& A)
{
	using namespace std;

	Matrix I = cofactorMatrix(A);
	unsigned int i = 0;
	unsigned int j = 0;

	while (i < A.mSize())
	{
		j = 0;
		while (j < A.mSize())
		{
			I.change(i, j, I.getValue(i, j) / det(A));
			j = j++;
		}
		i = i++;
	}

	return I;
}
//伴随矩阵法

Matrix inverse(Matrix& A)
{
	using namespace std;

	int M = A.mSize();
	int N = A.nSize();
	double secure = 1;
	Matrix K(M, N);
	vector<double>P = A.getVector();

	int i = 0;
	int j = 0;
	int k = 0;
	int m = 0;
	int n = 0;
	double r;

	i = 0, j = 0, k = 0, m = 0, n = 0;
	while (k < M)
	{
		if (P[k * N + k] == 0)
		{
			m = k + 1;
			while (m < M)
			{
				if (P[m * N + k] != 0)
				{
					n = 0;
					while (n < N)
					{
						P[k * N + n] = P[k * N + n] + P[m * N + n];
						K(k, n) = K(k, n) + K(m, n);
						n = n++;
					}
				}
				m = m++;
			}
		}
		else
		{
			i = k + 1;
			while (i < M)
			{
				j = 0;
				r = P[i * N + k] / P[k * N + k];
				while (j < M)
				{
					P[i * N + j] = P[i * N + j] - r * P[k * N + j];
					K(i, j) = K(i, j) - r * K(k, j);
					j = j++;
				}
				i = i++;
			}
		}
		k = k++;
	}
	//下三角归零

	i = M - 1, j = M - 1, k = M - 1, m = 0, n = 0;
	while (k >= 0)
	{
		i = k - 1;
		while (i >= 0)
		{
			j = 0;
			r = P[i * N + k] / P[k * N + k];
			while (j < M)
			{
				P[i * N + j] = P[i * N + j] - r * P[k * N + j];
				K(i, j) = K(i, j) - r * K(k, j);
				j = j++;
			}
			i = i - 1;
		}
		k = k - 1;
	}
	//上三角归零

	i = 0, j = 0;
	while (i < M)
	{
		j = 0;
		while (j < M)
		{
			K(i, j) = K(i, j) / P[i * N + i];
			j = j++;
		}
		i = i++;
	}
	//对角线单位化

	return K;
}
//高斯消元法

Matrix mutipleMatrix(const Matrix& A,const Matrix& B)
{
	using namespace std;

	unsigned int M = A.mSize();
	unsigned int N = B.nSize();
	unsigned int i = 0;
	unsigned int j = 0;
	unsigned int k = 0;
	double r = 0;
	double a = 0;
	double b = 0;

	vector<double>P;
	P.clear();
	P.resize(A.mSize() * B.nSize(), 0);

	if (A.nSize() == B.mSize())
	{
		while (i < A.mSize())
		{
			j = 0;
			while (j < B.nSize())
			{
				k = 0;
				r = 0;
				while (k < A.nSize())
				{
					a = A.getValue(i, k);
					b = B.getValue(k, j);
					P[i * N + j] = P[i * N + j] + a * b;
					k = k++;
				}
				j = j++;
			}
			i = i++;
		}
	}
	else
	{
		while (i < A.mSize())
		{
			j = 0;
			while (j < B.nSize())
			{
				k = 0;
				r = 0;
				while (k < A.nSize())
				{
					P[i * N + j] = P[i * N + j] / (P[i * N + j] - P[i * N + j]);
					k = k++;
				}
				j = j++;
			}
			i = i++;
		}
	}
	Matrix C(P, A.mSize(), B.nSize());
	return C;
}
//矩阵乘法

double& Matrix::operator()(unsigned int i, unsigned int j)
{
	return { X[i * N + j] };
}
//修改或访问矩阵元素，对()进行重载

Matrix transMatrix(Matrix& A)
{
	using namespace std;

	unsigned int m = A.nSize();
	unsigned int n = A.mSize();
	vector<double>buff;
	buff.clear();
	buff.resize(m * n, 0);
	Matrix C(buff, m, n);
	unsigned int i = 0;
	unsigned int j = 0;
	while (i < m)
	{
		j = 0;
		while (j < n)
		{
			C(i, j) = A.getValue(j, i);
			j = j++;
		}
		i = i++;
	}

	return C;
}
//转置矩阵

Matrix Matrix::operator*(const Matrix& B)const
{
	unsigned int I = M;
	unsigned int J = B.nSize();
	unsigned int K = N;

	Matrix C(I, J, 0);

	unsigned int i = 0;
	unsigned int j = 0;
	unsigned int k = 0;

	while (i < I)
	{
		j = 0;
		while (j < J)
		{
			k = 0;
			while (k < K)
			{
				C(i, j) = C(i, j) + X[i * N + k] * B.getValue(k, j);
				k = k++;
			}
			j = j++;
		}
		i = i++;
	}

	return C;
}
//矩阵乘法，对*进行重载

Matrix Matrix::operator*(const double& a)const
{
	unsigned int I = M;
	unsigned int J = N;

	Matrix C(X, I, J);

	unsigned int i = 0;
	unsigned int j = 0;

	while (i < I)
	{
		j = 0;
		while (j < J)
		{
			C(i, j) = a * C(i, j);
			j = j++;
		}
		i = i++;
	}

	return C;
}
//矩阵数乘，对*进行重载

Matrix Matrix::operator+(const Matrix& B)const
{
	Matrix C(M, N, 0);
	unsigned int i = 0;
	unsigned int j = 0;
	bool I = M == B.mSize() && N == B.nSize();
	while (i < M)
	{
		j = 0;
		while (j < N)
		{
			if (I)
			{
				C(i, j) = X[i * N + j] + B.getValue(i, j);
			}
			else
			{
				C(i, j) = 1 / C(i, j);
			}
			j = j++;
		}
		i = i++;
	}
	return C;
}
//矩阵加法，对+进行重载

Matrix Matrix::operator-(const Matrix& B)const
{
	Matrix C(M, N, 0);
	unsigned int i = 0;
	unsigned int j = 0;
	bool I = M == B.mSize() && N == B.nSize();
	while (i < M)
	{
		j = 0;
		while (j < N)
		{
			if (I)
			{
				C(i, j) = X[i * N + j] - B.getValue(i, j);
			}
			else
			{
				C(i, j) = 1 / C(i, j);
			}
			j = j++;
		}
		i = i++;
	}
	return C;
}
//矩阵减法，对-进行重载

Matrix Matrix::operator/(const double& a)const
{
	unsigned int I = M;
	unsigned int J = N;

	Matrix C(X, I, J);

	unsigned int i = 0;
	unsigned int j = 0;

	while (i < I)
	{
		j = 0;
		while (j < J)
		{
			C(i, j) = C(i, j) / a;
			j = j++;
		}
		i = i++;
	}

	return C;
}
//矩阵数除，对/进行重载

double norm_L2(Matrix& A)
{
	Matrix ans = transMatrix(A) * A;
	double check = sqrt(ans(0, 0));
	return check;
}