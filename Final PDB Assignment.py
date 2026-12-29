import re 
import os
import requests
import urllib.request
from urllib.request import urlopen
from urllib.error import URLError
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import math
   

#To check if the ID the user entered is 4 characters long of alphabets and numbers
def checkID(pdbID):
   return len(pdbID)==4 and pdbID.isalnum()

#we open the url using the identifier entered andcheck if it contains any content 
def downloadFile(pdbID):
    url = f"https://files.rcsb.org/view/{pdbID}.pdb"
    pdbfile = f"{pdbID}.pdb"
    response = requests.get(url)
    if response.status_code==200:
        print(response.text)
        return response.text
    return None


    
    
#we're looking for files that contain EXPDTA XRAY DIFFRACTION and REMARK with protein atoms greater than 0       
def determineStructure(content):
    for line in content.split('\n'):
        if line.startswith('EXPDTA') and 'X-RAY DIFFRACTION' not in line:
            return False
        if line.startswith('REMARK   2 RESOLUTION.') and float(line.split()[3]) > 0:
            return True
        
    return False


#we asked the user for identifiers and put them in a list
listOfpdbFiles = []       
IDs = input("Please enter one or more identifiers seperated by spaces: ")
IDs = IDs.split(" ")
#first we check their validity using the checkID function, if its not we remove it from the list
for ID in IDs:
    if checkID(ID)==False:
        IDs.remove(ID)
        print("The identifier "+ID+ " is not valid.")
#now we need to avoid downloading a pdbfile that is already downloaded by checking our os path for the inputted pdbID   
for ID in IDs:
    pdbfile = f"{ID}.pdb"
    if os.path.exists(pdbfile):
        listOfpdbFiles.append(pdbfile)
        print("File "+ pdbfile + " is already downloaded")          
        continue
    #we download it after making sure it hasnt been downloaded before
    content = downloadFile(ID)
    if content is None:
        print("The file "+ ID+ "pdb does not exist.")
        continue
    #same thing with the determine structure we delete the pdb id from the list if it doesnt apply 
    if not determineStructure(content):
        print("not determined")
        continue
    #if all the conditions apply then we open the file and write its content in f, and files to a list of valid pdb files 
    else:
        with open(pdbfile,'w')as f:
            f.write(content)
            listOfpdbFiles.append(pdbfile)
            print(pdbfile)       
          
print("1.ALL\n2.Per category\n3.Within category\n4.Specific AA")
option= input("Please choose a number: ")
def plotty(category,frequency, percentage)    :
    #to fit two bars for each category representing the frequency and percentage
    bar_width = 0.35

    # we calculate the position of bars on the x-axis for two datasets
    x = np.arange(len(category))  # the label locations

    #create figure 
    fig, ax1 = plt.subplots()

    #plot bars for the first dataset on the left y-axis 
    ax1.bar(x - bar_width/2, frequency, width=bar_width, color='b', label='Frequency')

    #create a twin axes sharing the x-axis
    ax2 = ax1.twinx()

    #plot bars for the second dataset on the right y-axis 
    ax2.bar(x + bar_width/2, percentage, width=bar_width, color='r', alpha=0.5, label='Percentage')

    # we set labels and titles for both y-axes
    ax1.set_xlabel("Category")
    ax1.set_ylabel('Frequency', color='b')
    ax2.set_ylabel('VPercentage', color='r')
    plt.title('Amino Acid Frequency and Percentage')

    #set x-axis tick labels
    ax1.set_xticks(x)
    ax1.set_xticklabels(category)

    #show legends
    ax1.legend(loc='upper left')
    ax2.legend(loc='upper right')

    #show plot
    plt.show()




def freq(listpdbFile):
    diction={}
    # we created this dictionary to assign each 3 letter code amino acid to its one letter code
    amino_acid = {
        'LYS': 'K', 'ALA': 'A', 'CYS': 'C', 'ASP': 'D', 'GLU': 'E', 'PHE': 'F',
        'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'MET': 'M', 'ASN': 'N',
        'PRO': 'P', 'GLN': 'Q', 'ARG': 'R', 'SER': 'S', 'THR': 'T', 'VAL': 'V',
        'TRP': 'W', 'TYR': 'Y'
    }
    for file in listpdbFile:
    #we open each file in the list and go over each line making sure to choose lines containing 'ATOM/
    #and 'CA' an look for line 17 to 20 which contain the 3 letter code, so we assign them to the list
    #and count the number of their occurence and add them in a dictionary called diction
    
       with open(file,"r") as f:
         for line in f :
            if line[0:4].strip() == 'ATOM' and line[13:15].strip() == 'CA':
                aa=line[17:20]
                if amino_acid[aa] in diction:
                     diction[amino_acid[aa]]+=1
                else:
                     diction[amino_acid[aa]]=1
   
    return diction





dictionaryofFreq = freq(listOfpdbFiles)
#print(dictionaryofFreq)
listt=dictionaryofFreq.values()
# we add  the frequencies of all the amino acids 
summ=sum(listt)
#print(summ)


                
if option=="1":
   dictionaryofPerc = {}
   # we create a dictionary with the same keys as the frequency dctionary but with percentages 
   #through dividing each frequency by the sum of all frequencies and x100
   for key in dictionaryofFreq :
       dictionaryofPerc[key]= (dictionaryofFreq[key]/summ)*100
       #we have to display the percentages in reverse numerical order
   sortedperc = {k: v for k, v in sorted(dictionaryofPerc.items(),key = lambda item: item[1], reverse=True)}
   for key in sortedperc.keys():
        print(key+"   "+str(dictionaryofFreq[key])+"    "+str(sortedperc[key]))
 
   #create list of freq,perc, and category to input them in plot  function
   keys1 = list(dictionaryofFreq.keys())
   freq1 = list(dictionaryofFreq.values())
   perc1 = list(dictionaryofPerc.values())
   plotty(keys1,freq1,perc1)
#we created a dictionary for each category so we can call it directly 
dictpolar={}
dictpolar["N"]=dictionaryofFreq["N"]
dictpolar["C"]=dictionaryofFreq["C"]
dictpolar["Q"]=dictionaryofFreq["Q"]
dictpolar["S"]=dictionaryofFreq["S"]
dictpolar["T"]=dictionaryofFreq["T"]
dictpolar["Y"]=dictionaryofFreq["Y"]

dictnonpolar={}
dictnonpolar["A"]=dictionaryofFreq["A"]
dictnonpolar["I"]=dictionaryofFreq["I"]
dictnonpolar["L"]=dictionaryofFreq["L"]
dictnonpolar["M"]=dictionaryofFreq["M"]
dictnonpolar["F"]=dictionaryofFreq["F"]
dictnonpolar["P"]=dictionaryofFreq["P"]
dictnonpolar["W"]=dictionaryofFreq["W"]
dictnonpolar["V"]=dictionaryofFreq["V"]
dictnonpolar["G"]=dictionaryofFreq["G"]

dictpos={}
dictpos["R"]=dictionaryofFreq["R"]
dictpos["H"]=dictionaryofFreq["H"]
dictpos["K"]=dictionaryofFreq["K"]

dictneg={}
dictneg["D"]=dictionaryofFreq["D"]
dictneg["E"]=dictionaryofFreq["E"]
#compute the sum of frequency of each category and add them in dictionaries
sumpolar = sum(dictpolar.values())
sumnonpolar = sum(dictnonpolar.values())
sumpos = sum(dictpos.values())
sumneg = sum(dictneg.values())
        

dictofCatfreq = {}
dictofCatfreq["Polar   "]=sumpolar
dictofCatfreq["NonPolar"]=sumnonpolar
dictofCatfreq["Positive"]=sumpos
dictofCatfreq["Negative"]=sumneg



if option=="2":
        dictofCatPerc = {}
        #same as option1
        for key in dictofCatfreq :
            dictofCatPerc[key]= (dictofCatfreq[key]/summ)*100
        sortedCatperc = {k: v for k, v in sorted(dictofCatPerc.items(),key = lambda item: item[1], reverse=True)}
    
       
        print("Category   "+" Frequency   "+"Percentage")
        for key in sortedCatperc:
            print(key+"     "+str(dictofCatfreq[key])+"       "+str(sortedCatperc[key]))
        #create list of freq,perc, and category to input them in plot  function
        keys2=list(dictofCatfreq.keys())
        freq2=list(dictofCatfreq.values())
        perc2=list(dictofCatPerc.values())
        plotty(keys2,freq2,perc2)
        

if option == "3":
    category = input("Please choose one of the following categories: Polar AA, NonPolar AA, Positive AA, Negative AA: ")
    #same as before but we need the user to choose a category so we can display all the aa in that category
    print("Category   "+"Frequency   "+"Percentage")
    if category == "Polar AA":
        dictofPolarPerc = {}
        for key in dictpolar :
            dictofPolarPerc[key]= (dictpolar[key]/sumpolar)*100
        sortedPolarPerc = {k: v for k, v in sorted(dictofPolarPerc.items(),key = lambda item: item[1], reverse=True)}
        for key in sortedPolarPerc :
            print(key+"           "+str(dictpolar[key])+"           "+str(dictofPolarPerc[key]))
            
            
        keys31=list(dictpolar.keys())
        freq31=list(dictpolar.values())
        perc31=list(dictofPolarPerc.values())  
        plotty(keys31,freq31,perc31)
         
         
    if category == "NonPolar AA":
        dictofNonPolarPerc = {}
        for key in dictnonpolar :
            dictofNonPolarPerc[key]= (dictnonpolar[key]/sumnonpolar)*100
        sortedNonPolarPerc = {k: v for k, v in sorted(dictofNonPolarPerc.items(),key = lambda item: item[1], reverse=True)}
        for key in sortedNonPolarPerc :
            print(key+"              "+str(dictnonpolar[key])+"          "+str(dictofNonPolarPerc[key]))
            
        keys32=list(dictnonpolar.keys())
        freq32=list(dictnonpolar.values())
        perc32=list(dictofNonPolarPerc.values())  
        plotty(keys32,freq32,perc32)
          
            
    if category == "Positive AA":
        dictofPosPerc = {}
        for key in dictpos :
            dictofPosPerc[key]= (dictpos[key]/sumpos)*100
        sortedPosPerc = {k: v for k, v in sorted(dictofPosPerc.items(),key = lambda item: item[1], reverse=True)}
        for key in sortedPosPerc :
            print(key+"              "+str(dictpos[key])+"           "+str(dictofPosPerc[key]))
            
            
        keys33=list(dictpos.keys())
        freq33=list(dictpos.values())
        perc33=list(dictofPosPerc.values())  
        plotty(keys33,freq33,perc33)
    
    
    if category == "Negative AA":
        dictofNegPerc = {}
        for key in dictneg :
            dictofNegPerc[key]= (dictneg[key]/sumneg)*100
        sortedNegPerc = {k: v for k, v in sorted(dictofNegPerc.items(),key = lambda item: item[1], reverse=True)}
        for key in sortedNegPerc :
            print(key+"             "+str(dictneg[key])+"          "+str(dictofNegPerc[key]) )  
        
        
        keys34=list(dictneg.keys())
        freq34=list(dictneg.values())
        perc34=list(dictofNegPerc.values())
        plotty(keys34,freq34,perc34)
  # we made this list to accept only the following one letter codes from the user   
allaa = "A C D E F G H I K L M N P Q R S T V W Y".split(" ")      
if option == "4":
    aa = input("Please enter the one-letter code of any amino acid: ")
    if aa not in allaa:
        print("Error: the input" + aa + " is invalid ")
    else:
        print (aa +"   "+ str((dictionaryofFreq[aa]/summ)*100)+"%")
        
        
        
def findCoor(pdbfile):
    #the coordinates are the present on lines 30 till 54 so we save each dimension in a variable
    with open(pdbfile, 'r') as f:
        coor = []
        for line in f:
            if line[0:4].strip() == 'ATOM' and line[13:15].strip() == 'CA':
               x = float(line[30:39])
               y = float(line[39:47])
               z = float(line[47:55])
                # we append these values to a list
               coor.append((x,y,z))
        return coor
#to compute the distance between the first and last atom we use the Euclidiean formula
def distance(coor):
    first_atom=np.array(coor[0])
    last_atom = np.array(coor[-1])
    deltax = first_atom[0] - last_atom[0]
    deltay = first_atom[1] - last_atom[1]
    deltaz = first_atom[2] - last_atom[2]
    
    square= deltax**2 + deltay**2 + deltaz**2
    distance = math.sqrt(square)
 
    return distance
distance_list =[]
#find the distnace of each file and place them in a list
for pdbfile in listOfpdbFiles:
    filecoor = findCoor(pdbfile)
    distancecoor = distance(filecoor)
    distance_list.append(distancecoor)
# finding the distribution statistics of the interatomic distances   
minimum = np.min(distance_list)
maximum = np.max(distance_list)
median = np.median(distance_list)
mean = np.mean(distance_list)
standarddev = np.std(distance_list)

#display them
print("The minimum distance is : "+ str(minimum))
print("The maximum distance is : "+ str(maximum))
print("The median distance is : "+ str(median))
print("The mean distance is : "+ str(mean))
print("The standard deviation of distance is : "+ str(standarddev))
#create the lists to enter in the plot function


statistics = ['Mean', 'Median', 'Min', 'Max',"Standard Deviation"]
values = [minimum, maximum, median, mean, standarddev]


plt.figure(figsize=(8, 6))
plt.plot(statistics, values, marker='o', linestyle='-', color='b', linewidth=2)
plt.title('Statistics Summary')
plt.xlabel('Statistics')
plt.ylabel('Values')
plt.grid(True)  #to show gridlines
plt.show()