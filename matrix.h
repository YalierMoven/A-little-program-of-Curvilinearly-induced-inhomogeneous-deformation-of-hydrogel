#pragma once

#include<vector>
#include<fstream>

class Matrix
{
public:

	Matrix();
	Matrix(std::vector<double>, unsigned int, unsigned int);//构造方法一
	Matrix(unsigned int, unsigned int, double);//构造方法二
	Matrix(unsigned int, unsigned int);//默认构造方法

public:

	unsigned int mSize()const;//访问行数
	unsigned int nSize()const;//访问列数
	std::vector<double>getVector();//访问Matrix类的矩阵元素值

	void change(unsigned int, unsigned int, double);//修改矩阵元素i，j的值为value
	double getValue(unsigned int, unsigned int)const;//访问矩阵元素i，j的值
	double& operator()(unsigned int, unsigned int);//修改或访问矩阵元素i，j的值，对()进行重载

	Matrix operator+(const Matrix&)const;//矩阵加法，对+进行重载
	Matrix operator-(const Matrix&)const;//矩阵减法，对-进行重载
	Matrix operator*(const Matrix&)const;//矩阵乘法，对*进行重载
	Matrix operator*(const double&)const;//矩阵数乘，对*进行重载
	Matrix operator/(const double&)const;//矩阵数除，对/进行重载

private:

	std::vector<double>X;
	unsigned int M;
	unsigned int N;

};

void printMatrix(Matrix&);//输出矩阵

void printMatrixCsv(Matrix&, std::ofstream&);//以CSV文件输出矩阵

double det(Matrix&);//矩阵行列式

double aMatrix(Matrix&, unsigned int, unsigned int);//计算余子式Aij

Matrix cofactorMatrix(Matrix&);//伴随阵

Matrix inverseMatrix(Matrix&);//逆阵（伴随阵法）

Matrix inverse(Matrix&);//逆阵（高斯消元法）

Matrix mutipleMatrix(Matrix&, Matrix&);//矩阵乘法

Matrix transMatrix(Matrix&);//转置

double norm_L2(Matrix& A);//向量的模