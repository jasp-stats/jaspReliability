import QtQuick
import JASP.Module

DataLibrary
{
	DataFile
	{
		name:			qsTr("Fear of Statistics")
		description:	qsTr("Responses of 2571 students on an SPSS Anxiety Questionnaire. <br><br> The example JASP file demonstrates the use of a classical unidimensional reliability analysis.<br><br> <i>Fictional data from Andy Field.</i>")
		path:			"examples/Fear of Statistics.jasp"
		dataFile:		"examples/Fear of Statistics.csv"
	}

	DataFile
	{
		name:			qsTr("ASRM - Mania Scale")
		description:	qsTr("Responses of 78 participants to the Altman Self-Rating Mania Scale (ASRM), from Nicolai & Moshagen (2018). The file demonstrates the use of a Bayesian unidimensional reliability analysis")
		path:			"examples/ASRM - Mania Scale.jasp"
		dataFile:		"examples/ASRM - Mania Scale.csv"
	}

	DataFile
	{
		name:			qsTr("Interrater Data from Shrout and Fleiss (1979)")
		description:	qsTr("Hypothetical data set from a paper on ICCs by Shrout and Fleiss (1979). The file demonstrates the use of classical intraclass correlation coefficients")
		path:			"examples/Interrater Data from Shrout and Fleiss (1979).jasp"
		dataFile:		"examples/Interrater Data from Shrout and Fleiss (1979).csv"
	}

	DataFile
	{
		name:			qsTr("ADD symptoms")
		description:	qsTr("The data sample consists of children (N=1162) who were rated by their parents on nine 5-point Likert-scale (0-4) items about attention deficit disorder (ADD) symptoms (Keulers & Hurks, 2021). The ordered response categories, 0, 1, 2, 3, and 4 represent the prevalence of a specific symptomatic behavior, ranging from 0 (never) to 4 (very often). For the ADD scale, a higher sum score indicates more ADHD symptoms. The file demonstrates the use of the score-related standard error of measurement.")
		path:			"examples/ADD symptoms.jasp"
		dataFile:		"examples/ADD symptoms.csv"
	}
}
