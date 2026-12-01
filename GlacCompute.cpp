
#include "GlacCompute.h"


using namespace std;

//Written before each block of results. --boot requires the format name: earlier versions wrote the same
//columns with other contents (and wrong values), which cannot be told apart from the numbers alone.
//Change the number if the meaning of the columns changes.
static const string resultFormat   = "compute-format=2";
static const string blockSeparator = "--------------------------- "+resultFormat;

typedef struct{
    char * buffer;
    unsigned int sizeRecordsRead;
} datachunk;


map<unsigned int, int>       threadID2Rank;
bool isGLF;
char sizeBytesFormat;

//queue< vector<string>  * >  * queueFilesToprocess;
//queue< vector<AlleleRecords>  * >  * queueFilesToprocess;
//queue< char                   * >  * queueFilesToprocess;
queue< datachunk  * >  * queueFilesToprocess;
//queue< char  * >  * queueFilesToprocess;

pthread_mutex_t  mutexTHREADID   = PTHREAD_MUTEX_INITIALIZER;
pthread_mutex_t  mutexQueue      = PTHREAD_MUTEX_INITIALIZER;
pthread_mutex_t  mutexCounter    = PTHREAD_MUTEX_INITIALIZER;
bool   doneReading;

vector<string> * populationNames;
bool allowUndefined=false;
bool paircoaRef=false;


GlacCompute::GlacCompute(){

}

GlacCompute::~GlacCompute(){

}

template <typename STAT> //type 
void *mainComputationThread(void * argc){

    vector<STAT *> * results =  static_cast<vector<STAT *> *>( argc ) ;

    int   rc;
    // int   stackIndex;
    string freqFileNameToUse;
    int rankThread=0;
    //vector < string >  * dataToUse;
    //vector < AlleleRecords >  * dataToUse;
    datachunk   * dataToUse;

    rc = pthread_mutex_lock(&mutexTHREADID);
    checkResults("pthread_mutex_lock()\n", rc);

    threadID2Rank[*(int *)pthread_self()]  = threadID2Rank.size()+1;
    rankThread = threadID2Rank[*(int *)pthread_self()];
    
    cerr<<"Thread #"<<rankThread <<" is starting"<<endl;

    rc = pthread_mutex_unlock(&mutexTHREADID);
    checkResults("pthread_mutex_unlock()\n", rc);

    bool warnedEmpty=false;
 checkqueue:    
    // stackIndex=-1;
    //check stack

    // cerr<<"Thread #"<<rankThread <<" started and is requesting mutex"<<endl;

    rc = pthread_mutex_lock(&mutexQueue);
    checkResults("pthread_mutex_lock()\n", rc);


    bool foundData=false;

   
    // cerr<<"Thread #"<<rankThread <<" started and is requesting data"<<endl;
    // cerr<<"Thread #"<<(unsigned int)pthread_self() <<" started "<<endl;
    //cout<<"Thread # "<<rankThread<<"TRes "<<results<<endl;

    // cout<<"Thread "<<(unsigned int)pthread_self()<<" taking mutex queue "<<endl;
    if(!queueFilesToprocess->empty()){    
	//cout<<"Thread #"<<rankThread <<" is requesting data"<<endl;
	//cout<<"Thread "<<(unsigned int)pthread_self()<<" taking mutex queue "<<endl;
 	foundData=true;
	dataToUse = queueFilesToprocess->front();
 	queueFilesToprocess->pop();
 	//cerr<<"Thread #"<<rankThread<<" is <<endl;
    }

    //cout<<"Thread #"<<rankThread <<" is requesting data "<<foundData<<" "<<doneReading<<" "<<endl;    
  
    //if(foundData) cout<<"size data "<<dataToUse->size()<<endl;

    if(!foundData){
 	if(doneReading){

	    rc = pthread_mutex_unlock(&mutexQueue);
	    checkResults("pthread_mutex_unlock()\n", rc);

	    cerr<<"Thread #"<<rankThread<<" is done"<<endl;
	    return NULL;	
 	}else{
	    //  cout<<"Queue is empty, thread #"<<rankThread<<" will sleep for 5 seconds and wait for data"<<endl;

	    rc = pthread_mutex_unlock(&mutexQueue);
	    checkResults("pthread_mutex_unlock()\n", rc);
	    if(!warnedEmpty){
		cerr<<"Queue is empty, thread #"<<rankThread<<" will wait for data, if this happens a lot, consider reducing the number of threads"<<endl;
		warnedEmpty=true;
	    }
 	    usleep(100000);

 	    goto checkqueue;	   
 	}
    }else{
	//release stack
	rc = pthread_mutex_unlock(&mutexQueue);
	checkResults("pthread_mutex_unlock()\n", rc);
    }


    //////////////////////////////////////////////////////////////
    //                BEGIN COMPUTATION                         //
    //////////////////////////////////////////////////////////////
    //cout<<"Thread #"<<rankThread<<" is starting computations"<<endl;
    // cout<<populationNames<<" "<<vectorToString(*populationNames)<<endl;
    // cout<<"Thread #"<<rankThread<<" is starting computations2"<<endl;
    //unsigned int count=0;
    // for(unsigned int i=0;i<=dataToUse->size();i++){
    // 	//count++;
    // 	cout<<"mcp "<<i<<"\t"<<(dataToUse->at(i))<<endl;
    // }

    //cout<<populationNames<<endl;
    STAT * statComputer = new STAT(populationNames,paircoaRef);
    // cout<<"Thread #"<<rankThread <<" addrt stat "<<statComputer<<endl;

    // for(unsigned i=0;i<dataToUse->size();i++){

    // 	//cout<<"Thread #"<<rankThread <<"  "<<i<<endl;

    // 	statComputer->computeStatSingle(&(dataToUse->at(i)),allowUndefined);

    // }
    //cout<<"Thread #"<<rankThread<<" building GP "<<dataToUse->sizeRecordsRead<<" size="<<int(sizeBytesFormat)<<" isGLF "<<isGLF<<endl;

    //cerr<<"BUFFERADDR "<<(void*)dataToUse->buffer<<endl;
    GlacParser gp ( dataToUse->buffer,
		    *populationNames,
		    dataToUse->sizeRecordsRead,
		    isGLF,
		    sizeBytesFormat);

    AlleleRecords  * currentRecord;
    unsigned int counterRecords=0;
    //cout<<"Thread #"<<rankThread<<" calling hasData() "<<endl;
    while(gp.hasData()){
	//cout<<"Thread #"<<rankThread<<" before hasData() "<<endl;
    	currentRecord = gp.getData() ;
	//cerr<<"coord gc "<<currentRecord->coordinate<<endl;
	//cerr<<"Thread #"<<rankThread<<" "<<*currentRecord<<endl;
	// cout<<"Thread #"<<rankThread<<" after hasData() "<<currentRecord->chri<<":"<<currentRecord->coordinate<<endl;
	if( ((counterRecords%10000)==0) && counterRecords!=0 ){
	    if(rankThread == 2){
		cerr<<"Thread #"<<rankThread<<" is at "<<thousandSeparator(counterRecords)<<endl;
	    }
	}
	counterRecords++;
    	statComputer->computeStatSingle(currentRecord,allowUndefined);

    	//cout<<test->print()<<endl;
    }
    //cout<<"Thread #"<<rankThread<<" DONE hasData() "<<endl;    
    // //TODO set parser
    // GlacParser gp                  ("");    
    // //GlacParser gp                  (dataToUse,*populationNames);    
    // AlleleRecords  * currentRecord;

    // while(gp.hasData()){
    // 	currentRecord = gp.getData() ;

    // 	statComputer->computeStatSingle(currentRecord,allowUndefined);

    // 	//cout<<test->print()<<endl;
    // }
    //cout<<"Thread #"<<rankThread <<" read "<<count<<" records "<<results->size()<<endl;

    //delete(dataToUse);
    //////////////////////////////////////////////////////////////
    //                  END COMPUTATION                         //
    //////////////////////////////////////////////////////////////
    
    delete dataToUse->buffer;
    delete dataToUse;

    //COUNTERS
    rc = pthread_mutex_lock(&mutexCounter);
    checkResults("pthread_mutex_lock()\n", rc);

    //cerr<<"Thread #"<<rankThread <<" is done with computations"<<endl;

    results->push_back(statComputer);

    //outputToPrint.push_back(toAddToLog);
    
    //cout<<"Thread #"<<rankThread <<" is re-starting"<<endl;

    rc = pthread_mutex_unlock(&mutexCounter);
    checkResults("pthread_mutex_unlock()\n", rc);


    goto checkqueue;	   


    

    
    //cout<<"Thread "<<rankThread<<" ended "<<endl;
    return NULL;
    
}



template <class STAT> //type 
class parallelP{  

public:
    void launchThreads(const string & filename,int numberOfThreads,int sizeBins,const string & dnaDistMode, const bool performBoot, const bool paircoaRef );
};//end class parallelP

//template <class STAT> //type 

// template <typename STAT> 
// vector<STAT> results;

template <class STAT> //type 
void parallelP<STAT>::launchThreads(const string & filename,int numberOfThreads,int sizeBins,const string & dnaDistMode, const bool performBoot , const bool paircoaRef ){
    
    doneReading=false;
    //queueFilesToprocess = new queue< vector< string >  * >()  ;
    //queueFilesToprocess = new queue< vector< AlleleRecords >  * >()  ;
    queueFilesToprocess   = new queue< datachunk  * > ();

    //rmd
    // igzstream myFile;
    // myFile.open(filename.c_str(), ios::in);
    // vector<string> lines;

    GlacParser gp (filename);
    vector<string>     chri2chr = gp.getChrKnown();

    if(!gp.isACFormat()){
	cerr<<"GlacCompute: The file "<<filename<<" is not in ACF format"<<endl;
	exit(1);
    }else{
	isGLF=false;
	sizeBytesFormat = int(gp.getSizeOf1DataPoint());
    }
    
    for(unsigned int i=0;i<gp.getPopulationsNames()->size();i++){
	populationNames->push_back(gp.getPopulationsNames()->at(i));
    }

    // vector<string> populationNames;
    //unsigned int numberPopulations;
   
    //allowUndefined  = false;
    //populationNames = mp.getPopulationsNames();

    pthread_mutex_init(&mutexTHREADID,   NULL); 
    pthread_mutex_init(&mutexQueue,      NULL); 
    pthread_mutex_init(&mutexCounter,    NULL);

    pthread_t             thread[numberOfThreads];  
    int                   rc=0;   
    vector<STAT * > * results=new vector<STAT *>();
    //cout<<"res "<<results<<endl;
    //launchThreads(numberOfThreads,*thread);
    for(int i=0;i<numberOfThreads;i++){
        rc = pthread_create(&thread[i], NULL, mainComputationThread<STAT>, results); 
        checkResults("pthread_create()\n", rc); 
    }                                          

    //threads are running here  
    //map<string,int> chr2index;//can be obtained from parser
    //map<string,uint16_t> chri2chr;

    //int chr2indexCurrent=0;
    //uint16_t chriLast=UINT16_MAX;

    //    int indexBin;
    //    int lastBin=-1;
    //int chrBin=-1;

    // AlleleRecords  * currentRecord;
    //vector< string  > * vecForBin;
    // vector< AlleleRecords  > * vecForBin;
    //vector< AlleleRecords  > * vecForBin;
       
    //if (myFile.good()){

    //string line;
    //while ( getline (myFile,line)){
    //AlleleRecords * arr;
    
    //while(gp.hasData()){
    //arr = gp.getData();

    //char * buffer = new char [sizeBlock*gp.getSizeRecord()];
    //char * buffer;
    //int sizeRecordsRead=0;

    datachunk * chunkToAdd      = new datachunk;
    uint32_t coordinate=0;
    uint16_t chri=UINT16_MAX;
    try {
	chunkToAdd->buffer          = new char [sizeBins*gp.getSizeRecord()];
    } catch (std::bad_alloc&) {
	cerr<<"Could not allocate a buffer of size "<<(sizeBins*gp.getSizeRecord())<<endl;
	exit(1);
    }

    //cout<<"CREATING BUFFER1 "<<(void*)chunkToAdd->buffer<<endl;
    
    chunkToAdd->sizeRecordsRead = 0;
    // cout<<"chunkToAdd1 "<<chunkToAdd<<endl;
    // cout<<"chunkToAdd buffer #"<<(void *) chunkToAdd->buffer<<"#"<<endl;
    // cout<<"size records "<<(gp.getSizeRecord())<<endl;
    // cout<<"buffer size "<<(sizeBins*gp.getSizeRecord())<<endl;
    // cerr<<"size bins "<<sizeBins<<endl;
    // cout<<"chunkToAdd2 "<<chunkToAdd<<" "<<&chunkToAdd<<endl;

    //the return value depends if we could read all of the buffer size requested
    bool rbdReturn = gp.readBlockData(chunkToAdd->buffer,sizeBins,&chunkToAdd->sizeRecordsRead,&chri,&coordinate);
    // cout<<"rbdReturn "<<rbdReturn<<endl;
    // cout<<"chunkToAdd3 "<<chunkToAdd<<" "<<&chunkToAdd<<endl;
    //exit(1);
    while( rbdReturn ){//while we can read full buffer
	//cout<<*arr<<endl;
	cerr<<"GlacCompute reading new bin, currently  "<<chri2chr[chri]<<":"<<thousandSeparator(coordinate)<<" size="<<chunkToAdd->sizeRecordsRead<<endl;
	
	int rc = pthread_mutex_lock(&mutexQueue);
	checkResults("pthread_mutex_lock()\n", rc);
	
		
	bool needToAskMutex=false;
	bool warnedFull=false;
	//add old
	while( int(queueFilesToprocess->size()) > numberOfThreads ){
	    needToAskMutex=true;
	    //unlock mutex
	    rc = pthread_mutex_unlock(&mutexQueue);
	    checkResults("pthread_mutex_unlock()\n", rc);
	    
	    if(!warnedFull){
	        cerr<<"queue is full, waiting for the threads"<<endl;
	        warnedFull=true;
	    }
	    usleep(100000);
	}

	if(needToAskMutex){
	    rc = pthread_mutex_lock(&mutexQueue);
	    checkResults("pthread_mutex_lock()\n", rc);
	}
		
	queueFilesToprocess->push(chunkToAdd);

	rc = pthread_mutex_unlock(&mutexQueue);
	checkResults("pthread_mutex_unlock()\n", rc);
	
	chunkToAdd                  = new datachunk;
	chunkToAdd->buffer          = new char [sizeBins*gp.getSizeRecord()];
	//cout<<"CREATING BUFFER2 "<<(void*)chunkToAdd->buffer<<endl;
	chunkToAdd->sizeRecordsRead = 0;
	

	//cout<<"p1#"<<arr->chr<<"\t"<<arr->coordinate<<endl;
	//vecForBin->push_back(*arr);
	//vecForBin->push_back(*arr);

	//cout<<"p2#"<<arr->chr<<"\t"<<arr->coordinate<<endl;
	//vecForBin->push_back(line);
	rbdReturn = gp.readBlockData(chunkToAdd->buffer,sizeBins,&chunkToAdd->sizeRecordsRead,&chri,&coordinate);
    }//done reading

    cerr<<"done reading, adding final chunk at "<<chri2chr[chri]<<":"<<thousandSeparator(coordinate)<<" size="<<chunkToAdd->sizeRecordsRead<<endl;
    // cout<<"chunkToAdd "<<chunkToAdd<<endl;
    // cout<<"chri "<<chri<<endl;
    // cout<<"coordinate "<<coordinate<<endl;
    // cout<<"done reading  "<< chunkToAdd->sizeRecordsRead<<endl;


    //adding the last chunk
    rc = pthread_mutex_lock(&mutexQueue);
    checkResults("pthread_mutex_lock()\n", rc);
	
		
    bool needToAskMutex=false;
    bool warnedFull=false;
    //add old
    while( int(queueFilesToprocess->size()) > numberOfThreads ){
	needToAskMutex=true;
	//unlock mutex
	rc = pthread_mutex_unlock(&mutexQueue);
	checkResults("pthread_mutex_unlock()\n", rc);
	    
	if(!warnedFull){
	    cerr<<"queue is full, waiting for the threads"<<endl;
	    warnedFull=true;
	}
	usleep(100000);
    }

    if(needToAskMutex){
	rc = pthread_mutex_lock(&mutexQueue);
	checkResults("pthread_mutex_lock()\n", rc);
    }
    
    if(chunkToAdd->sizeRecordsRead>0)
	queueFilesToprocess->push(chunkToAdd);

    rc = pthread_mutex_unlock(&mutexQueue);
    checkResults("pthread_mutex_unlock()\n", rc);
	

    //queueFilesToprocess->push(vecForBin);//adding last bin
    //queueFilesToprocess->push(buffer);//adding last bin
    //queueFilesToprocess->push(chunkToAdd);//adding last bin

    //myFile.close();

    // }else{
    // 	cerr << "Unable to open file "<<filename<<endl;
    // 	exit(1);
    // }
    


    doneReading=true;
    //waiting for threads to finish
    for (int i=0; i <numberOfThreads; ++i) {
        rc = pthread_join(thread[i], NULL); 
        checkResults("pthread_join()\n", rc);
    }
    //cout<<"ALL DONE1"<<endl;
    pthread_mutex_destroy(&mutexQueue);   
    pthread_mutex_destroy(&mutexCounter);
    pthread_mutex_destroy(&mutexTHREADID);
    //cout<<"ALL DONE2"<<endl;



    //DO jacknifing
    if(results->size()>1){
	cerr<<"GlacCompute, done main computations, performing jackknifing"<<endl;
	//cout << "VEC "<<vectorToString( *((*results->at(0)).populationNames) )<<endl;
	STAT * allResults=new STAT((*results->at(0)));
	// cout << "VEC "<<vectorToString( *((*results->at(0)).populationNames) )<<endl;
	// cout<<"done all1"<<endl;
	// cout<<allResults->print()<<endl;
	// cout<<"done all2"<<endl;
	vector<STAT * > * jacknife=new vector<STAT *>();

	for (unsigned int i=1; i<results->size() ; ++i) {    
	    //cout<<"add\t"<<i<<endl;	
	    (*allResults)+=(*results->at(i));
	    // //cout<<"done dd1"<<endl;
	    // cout<<allResults->print()<<endl;
	    // cout<<"done dd2"<<endl;
	}

	for (unsigned int i=0; i<results->size() ; ++i) {    
	    // cout<<i<<"\n#####\n"<<endl;
	    //	cout<<results->at(i)<<endl;
	    cout<<blockSeparator<<endl;
	    cout<<results->at(i)->print()<<endl;
	    //	cout<<i<<"\n#####\n"<<endl;
	}
	
	if( performBoot ){
	    for (unsigned int i=0; i<results->size() ; ++i) {    
		STAT * test;

		try{
		    test=new STAT (*allResults); //creating a copy
		}catch(std::bad_alloc&) {
		    cerr<<"jackknife #"<<(i+1)<<", allocation failed, use a machine with more memory "<<endl;
		  exit(1);
		}


		*test-=(*results->at(i)); //removing ith block
		jacknife->push_back(test); 
		//cout<<"ji "<<i<<endl<<test->print()<<endl;
	    }
	    
	    cout<<"---------------ALL---------------"<<endl;
	    //cerr<<"done all1"<<endl;
	    //COMMENT allResults contains a matrix of AvgCoaResults
	    //add a method for jacknife in allResults
	    cout<<allResults->printWithBootstraps(jacknife,dnaDistMode);
	    //cout<<allResults->print()<<endl;
	    //cout<<"done all2"<<endl;
	}
    }else{
	if( !performBoot ){
	    cout<<blockSeparator<<endl;
	    cout<<results->at(0)->print()<<endl;
	}else{//need to perform boot
	    cerr<<"GlacCompute: There is only a single bin, cannot perform a jacknife, please run with more data"<<endl;
	}
    }
    pthread_exit(NULL); 
    //cout<<"ALL DONE3"<<endl;
}

string GlacCompute::usage() const{
    string usage=string("glactools")+" compute [options]  <ACF file>"+
                                    "\nThis program computers summary stats on ACF files\n\n"+
	
	                            "Options:\n"+ 
	"\t"+"-p [stats]"  +"\t\t" +"Statistics to use:\n"+
         			      "\t"+"    paircoa"+"\tTo compute pairwise average coalescence\n"+
	//			      "\t"+"    fst"+"\t\t\tTo compute pairwise Fst (Weir and Cockerham's 1984)\n"+
			    "\t"+"    dstat"+"\t\tTo compute triple-wise D-statistics\n"+
        	            "\t"+"    dist"+"\t\tTo compute simple pairwise distance\n"+
	                    "\t"+"    f3  "+"\t\tF3 stats (Pickrell implementation)\n"+
	                    "\t"+"    f2  "+"\t\tF2 stats (Pickrell implementation)\n"+

	"\n"+
                       	//"\t"+"    f2"+"\t\tF2 stats (Pickrell implementation)\n\n"+
			    //   "\t"+"    For the \"dist\" mode, specify the model:\n"+
			    //   "\t"+"    "+"\t--model [model]\tUse this model for DNA distance\n"+
                            //   "\n"+
	                    //   "\t"+"    "+"\tnone\t"+           "all mutations with equal footing (default)\n"+
			    //   "\t"+"    "+"\tJC69\t"+		"Jukes Cantor 1969\n"+
			    //   "\t"+"    "+"\tK80\t"+		"Kimura 1980\n"+
                            // //"\t"+"    "+"\t\t\tHKY85\t"+		"Hasegawa, Kishino and Yano 1985\n"+
                              "\n"+
	"\t"+"--ref"  +"\t\t\t" +"Force one pop to be the reference for paircoa, useful for QC control  (Default: "+stringify(paircoaRef)+")\n"+

	"\t"+"-u"  +"\t\t\t" +"Allow undefined sites (0,0) for certain individuals/pops, can cause ascertainment bias (Default: "+stringify(allowUndefined)+")\n"+
	"\t"+"-t [threads]"  +"\t\t" +"Threads to use (Default: "+stringify(numberOfThreads)+")\n"+
        "\t"+"-s [size bin]" +"\t\t" +"Size of bins (Default: "+stringify(sizeBins)+")\n"+
        "\t"+"--noboot"      +"\t\t" +"Skip the bootstrap, recommended for large datasets (Default: "+booleanAsString(!performBoot)+")\n"+
        "\t"+"--boot"        +"\t\t" +"If you have multiple chunks computed using --noboot, use this option to combine them\n"+
        "\t"+"     "        +"\t\t"  +"and just perform the bootstaps, you need to specify the option files as arguments\n"+
        "\t"+"     "        +"\t\t"  +"(Default: "+booleanAsString(justBoot)+")\n"+
	"\n";


    return usage;
}



//number of values after the name on a row of --noboot output: six categories of sites
static unsigned int valuesPerResultRow(const string & program){
    if(program == "dstat")	return 6*5;
    if(program == "paircoa")	return 6*10;
    if(program == "dist")	return 6*19;
    return 6*8;//f2 and f3
}

static unsigned int countValues(const string & row){
    vector<string> fields = allTokens(row,'\t');
    unsigned int values=0;
    for(unsigned int i=1;i<fields.size();i++)//the first field is the name
	if(!fields[i].empty())
	    values++;
    return values;
}

static unsigned int occurrences(const string & text,const string & pattern){
    unsigned int count=0;
    for(size_t at=text.find(pattern); at!=string::npos; at=text.find(pattern,at+pattern.size()))
	count++;
    return count;
}

//whether the population names on a row of --noboot output can be told apart
static bool unambiguousRowName(const string & program,const string & name){
    if(program == "dstat")	return occurrences(name,"-") == 1 && occurrences(name,"@") == 1;
    if(program == "f3")		return occurrences(name,";") == 1 && occurrences(name,",") == 1;
    if(program == "f2")		return occurrences(name," - ") == 1;
    return occurrences(name,"-") == 1;//paircoa and dist
}

template <class STAT> //type 
void GlacCompute::bootFromResults(vector<string> * arguments,STAT * stattouse ){
    
    ////////////////////////////////
    //READING PREVIOUS RESULTS   ///
    ////////////////////////////////
    vector<STAT * > * results=new vector<STAT *>();
    //cerr<<"bootFromResults"<<endl;
    unsigned int expectedRows=0;//every block has one row per combination of populations
    for(unsigned int i=0;i<arguments->size();i++){
	igzstream myfileResults;
	myfileResults.open(arguments->at(i).c_str(), ios::in);
	if (!myfileResults.good()){
	    cerr<<"Cannot open file "<<arguments->at(i)<<endl;
	    exit(1);
	}

	cerr<<"Reading file "<<arguments->at(i)<<endl;
	//a file from --noboot holds one table per block, each after a line of dashes; every table is one jackknife block
	string strResults;
	string lineResults;
	unsigned int blocksInFile=0;
	unsigned int rowsInBlock=0;
	bool inCurrentFormat=false;//whether the last separator line names the current format
	bool moreLines=true;
	while(moreLines){
	    moreLines = bool(getline(myfileResults,lineResults));
	    bool isSeparator = moreLines && strBeginsWith(lineResults,"---");
	    if(isSeparator && lineResults.find("ALL") != string::npos){
		cerr<<"GlacCompute: ERROR: "<<arguments->at(i)<<" already contains combined results, --boot needs the output of --noboot"<<endl;
		exit(1);
	    }
	    if(isSeparator)
		inCurrentFormat = lineResults.find(resultFormat) != string::npos;
	    if(moreLines && !isSeparator){
		if(!lineResults.empty()){
		    if(!inCurrentFormat){
			cerr<<"GlacCompute: ERROR: "<<arguments->at(i)<<" was not written with \"compute --noboot\" by this version of glactools. Version 1.0.10 and earlier wrote results that cannot be combined correctly: run \"glactools compute --noboot\" again with this version"<<endl;
			exit(1);
		    }
		    //a truncated file or the results of another statistic would otherwise be read as numbers
		    if(countValues(lineResults) != valuesPerResultRow(program)){
			cerr<<"GlacCompute: ERROR: "<<arguments->at(i)<<" is truncated or does not contain -p "<<program<<" results, expected "<<valuesPerResultRow(program)<<" values on the row starting with \""<<lineResults.substr(0,40)<<"\""<<endl;
			exit(1);
		    }
		    string rowName = lineResults.substr(0,lineResults.find('\t'));
		    if(!unambiguousRowName(program,rowName)){
			cerr<<"GlacCompute: ERROR: cannot split \""<<rowName<<"\" into population names. --boot -p "<<program<<" cannot read names containing the characters that separate them (\"-\", or for dstat also \"@\", for f3 \";\" and \",\"); see \"glactools rename\""<<endl;
			exit(1);
		    }
		    strResults+=lineResults+"\n";
		    rowsInBlock++;
		}
		continue;
	    }
	    if(!strResults.empty()){
		if(expectedRows == 0)
		    expectedRows = rowsInBlock;
		if(rowsInBlock != expectedRows){
		    cerr<<"GlacCompute: ERROR: a block in "<<arguments->at(i)<<" has "<<rowsInBlock<<" rows instead of "<<expectedRows<<", the file is truncated or has other populations"<<endl;
		    exit(1);
		}
		rowsInBlock=0;
		STAT * statComputer = new STAT();
		statComputer->read(strResults);
		results->push_back(statComputer);
		strResults.clear();
		blocksInFile++;
	    }
	}
	if(blocksInFile == 0){
	    cerr<<"GlacCompute: ERROR: no results in file "<<arguments->at(i)<<endl;
	    exit(1);
	}
	cerr<<"Read "<<blocksInFile<<" block(s) from "<<arguments->at(i)<<endl;
    }
    //    exit(1);

    cerr<<"reading done, starting jacknifing"<<endl;
    //DO jacknifing
    if(results->size()>1){
	//cout << "VEC "<<vectorToString( *((*results->at(0)).populationNames) )<<endl;
	STAT * allResults=new STAT((*results->at(0)));
	// cout << "VEC "<<vectorToString( *((*results->at(0)).populationNames) )<<endl;
	// cout<<"done all1"<<endl;
	// cout<<allResults->print()<<endl;
	// cout<<"done all2"<<endl;
	vector<STAT * > * jacknife=new vector<STAT *>();

	for (unsigned int i=1; i<results->size() ; ++i) {    
	    //cout<<"add\t"<<i<<endl;	
	    (*allResults)+=(*results->at(i));
	    // //cout<<"done dd1"<<endl;
	    // cout<<allResults->print()<<endl;
	    // cout<<"done dd2"<<endl;
	}

	// for (unsigned int i=0; i<results->size() ; ++i) {    
	//     // cout<<i<<"\n#####\n"<<endl;
	//     //	cout<<results->at(i)<<endl;
	//     cout<<"---------------------------"<<endl;
	//     cout<<results->at(i)->print()<<endl;
	//     //	cout<<i<<"\n#####\n"<<endl;
	// }
	
	if( performBoot ){
	    for (unsigned int i=0; i<results->size() ; ++i) {    
		cerr<<"jackknife #"<<(i+1)<<" of "<<results->size()<<endl;
		STAT * test =new STAT (*allResults); //creating a copy
		*test-=(*results->at(i)); //removing ith block
		jacknife->push_back(test); 
		//cout<<"ji "<<i<<endl<<test->print()<<endl;
	    }
	    
	    cout<<"---------------ALL---------------"<<endl;
	    //cerr<<"done all1"<<endl;
	    //COMMENT allResults contains a matrix of AvgCoaResults
	    //add a method for jacknife in allResults
	    cout<<allResults->printWithBootstraps(jacknife,dnaDistMode);
	    //cout<<allResults->print()<<endl;
	    //cerr<<"done all2"<<endl;
	}

	delete(jacknife);
	delete(allResults);
    }else{
	if( !performBoot ){
	    cout<<blockSeparator<<endl;
	    cout<<results->at(0)->print()<<endl;
	}else{//need to perform boot
	    cerr<<"GlacCompute: There is only a single bin, cannot perform a jacknife, please run with more data"<<endl;
	}
    }
    cerr<<"jacknifing done"<<endl;

    delete(results);
}

int GlacCompute::run(int argc, char *argv[]){

    //int main (int argc, char *argv[]) {


    if(argc == 1 ||
       (argc == 2 && (string(argv[1]) == "-h" || string(argv[1]) == "--help") )
       ){
	cerr << "Usage "<<usage()<<endl;
	return 1;       
    }

    populationNames = new 	vector<string>  ();
    //cout<<"run()"<<endl;
    //cout<<populationNames<<" "<<vectorToString(*populationNames)<<endl;

    bool dnaDistModeSpecified=false;
    dnaDistMode              ="none";
    int lastOpt=argc-1;//index of the first file for --boot, the last argument if there is only one

    for(int i=1;i<(argc-1);i++){ 
	//cerr<<i<<" "<<string(argv[i])<<endl;
	if((string(argv[i]) == "-")  ){
            lastOpt=i;
            break;          
        }
	
	if(string(argv[i])[0] != '-' ){
            lastOpt=i;
            break;
        }

	
        if(string(argv[i]) == "-t" ){
            numberOfThreads=destringify<int>(argv[i+1]);
            i++;
            continue;
        }

        if(string(argv[i]) == "-u" ){
            allowUndefined=true;
            continue;
        }

        if(string(argv[i]) == "--noboot" ){
	    performBoot=false;
            continue;
        }

        if(string(argv[i]) == "--boot" ){
	    justBoot=true;
            continue;
        }

        if(string(argv[i]) == "--ref" ){
	    paircoaRef=true;
            continue;
        }

        if(string(argv[i]) == "-s" ){
	    sizeBins=destringify<int>(argv[i+1]);
            i++;
            continue;
        }

        if(string(argv[i]) == "-p" ){
	    program=string(argv[i+1]);
            i++;
            continue;
        }

        if(string(argv[i]) == "-p" ){
	    program=string(argv[i+1]);
            i++;
            continue;
        }

        if(string(argv[i]) == "--model" ){
	    dnaDistMode=string(argv[i+1]);
	    dnaDistModeSpecified=true;
            i++;
            continue;
        }

        cerr<<"Wrong option "<<argv[i]<<endl;
        return 1;

    }
    
    if(dnaDistMode != "none" && dnaDistMode != "JC69"){
	cerr<<"GlacCompute: ERROR: unknown model for --model: "<<dnaDistMode<<", use none or JC69"<<endl;
	return 1;
    }
    DistAlleleCounter::printModel = dnaDistMode;

    if( dnaDistModeSpecified ){
	if(program != "dist"){
	    cerr<<"GlacCompute: ERROR: Cannot specify --model if the option \"dist\" is not used "<<endl;
	    return 1;	    
	}
    }

    if(program == "fst"){//SumStatFst was never completed and crashes
	cerr<<"GlacCompute: ERROR: fst is not implemented"<<endl;
	return 1;
    }

    if(justBoot){//just perform bootstaps
	vector<string> * arguments=new vector<string>();
	for(int i=lastOpt;i<argc;i++){		
	    arguments->push_back( string(argv[i]) );
	}
	
	if(program == "dstat"){	    	    
	    SumStatD * st=new SumStatD();
	    bootFromResults(arguments,st);
	    delete(st);	    
	}else{
	    if(program == "dist"){				
		SumStatDist * st=new SumStatDist();
		bootFromResults(arguments,st);	       
		delete(st);
	    }else{
		if(program == "f3"){				
		    SumStatF3 * st=new SumStatF3();
		    bootFromResults(arguments,st);	       
		    delete(st);	    
		}else{
		    if(program == "f2"){				
			SumStatF2 * st=new SumStatF2();
			bootFromResults(arguments,st);	       
			delete(st);	    
		    }else{			
			if(program == "paircoa"){				
			    SumStatAvgCoa * st=new SumStatAvgCoa();
			    bootFromResults(arguments,st);	       
			    delete(st);	    
			}else{
			    cerr<<"GlacCompute: to implement (coming soon) "<<endl;
			    return 1;	    
			}
		    }
		}
	    }
	}
	delete(arguments);
    
    }else{
	if(program == "paircoa"){
	    parallelP<SumStatAvgCoa> pToRun;
	    pToRun.launchThreads(string(argv[argc-1]),numberOfThreads,sizeBins,dnaDistMode,performBoot,paircoaRef);
	}else{
	    if(program == "dstat"){
		parallelP<SumStatD> pToRun;
		pToRun.launchThreads(string(argv[argc-1]),numberOfThreads,sizeBins,dnaDistMode,performBoot,paircoaRef);
	    }else{
		if(program == "fst"){
		    parallelP<SumStatFst> pToRun;
		    pToRun.launchThreads(string(argv[argc-1]),numberOfThreads,sizeBins,dnaDistMode,performBoot,paircoaRef);
		}else{
		    if(program == "dist"){
			parallelP<SumStatDist> pToRun;
			pToRun.launchThreads(string(argv[argc-1]),numberOfThreads,sizeBins,dnaDistMode,performBoot,paircoaRef);	    
		    }else{
			if(program == "f3"){
			    parallelP<SumStatF3> pToRun;
			    pToRun.launchThreads(string(argv[argc-1]),numberOfThreads,sizeBins,dnaDistMode,performBoot,paircoaRef);	    
			}else{
			    if(program == "f2"){
				parallelP<SumStatF2> pToRun;
				pToRun.launchThreads(string(argv[argc-1]),numberOfThreads,sizeBins,dnaDistMode,performBoot,paircoaRef);	    
			    }else{
				cerr<<"Wrong program "<<program<<endl;
				return 1;
			    }
			}
		    }
		}
	    }
	}
    }	
    return 0;
}



// #ifdef OLD
// 	exit(1);
// 	if( chri !=  chriLast ){  //=UINT16_MAX)
// 	    //chr2index[ chrS ]  = (chr2indexCurrent++);//adding
// 	    chriLast = chri;
// 	    // if(lastBin != -1)
// 	    // 	currentBin = lastBin+1+currentBin;
// 	    if(chrBin == -1){
// 		chrBin = 0;
// 	    }else{
// 		chrBin = lastBin +1; //a step above the last bin
// 	    }
	    
// 	    cerr<<"new chr found, processing chr #: "<<chri2chr[ chri ]<<endl;
// 	    //(chrS)<<endl;
// 	}
	
// 	int currentBin = chrBin+(coordinate/sizeBins);	
// 	cout<<"GlacCompute chri "<<lastBin<<" "<<currentBin<<endl;

// 	if(lastBin != currentBin){
// 	    //cout<<"2: "<<arr->chr<<"\tc="<<arr->coordinate<<"\tbin="<<(currentBin)<<endl;

// 	    //cout<<"new bin"<<endl;
// 	    if( (currentBin%10)==0){
// 		//cerr<<"processing : "<<chrBin<<":"<<coordSUI<<endl;
// 		cerr<<"processing chr #: "<<(chri2chr[ chri ])<<":"<<coordinate<<endl;
// 	    }

// 	    if(lastBin == -1){ //first bin
// 		cout<<"new bin first"<<endl;
// 		//re-init
// 		//vecForBin =  new vector< AlleleRecords > ();				
// 		//vecForBin->reserve(sizeBins);
// 		//buffer = new char [sizeBlock*gp.getSizeRecord()];
// 		datachunk * chunkToAdd      = new datachunk;
// 		chunkToAdd->buffer          = new char [sizeBins*gp.getSizeRecord()];
// 		cout<<"CREATING BUFFER2 "<<(void*)chunkToAdd->buffer<<endl;
// 		chunkToAdd->sizeRecordsRead = 0;
		
// 		//vecForBin =  new vector< string > ();		

// 		lastBin=currentBin;
// 	    }else{

// 		int rc = pthread_mutex_lock(&mutexQueue);
// 		checkResults("pthread_mutex_lock()\n", rc);
// 		//cout<<"new bin old\t"<<int(queueFilesToprocess->size())<<"\tresadr\t"<<results<<"\tressize\t"<<results->size()<<endl;
		
// 		bool needToAskMutex=false;
// 		//add old
// 		while( int(queueFilesToprocess->size()) > numberOfThreads ){
// 		    needToAskMutex=true;
// 		    //unlock mutex
// 		    rc = pthread_mutex_unlock(&mutexQueue);
// 		    checkResults("pthread_mutex_unlock()\n", rc);

// 		    //cout<<"Queue is full main threads will sleep for 10 seconds and wait for threads to finish"<<endl;
// 		    sleep(4);
// 		}

// 		if(needToAskMutex){
// 		    rc = pthread_mutex_lock(&mutexQueue);
// 		    checkResults("pthread_mutex_lock()\n", rc);
// 		}
		
// 		//queueFilesToprocess->push(vecForBin);
// 		//buffer = new char [sizeBlock*gp.getSizeRecord()];
// 		queueFilesToprocess->push(chunkToAdd);

// 		rc = pthread_mutex_unlock(&mutexQueue);
// 		checkResults("pthread_mutex_unlock()\n", rc);
		
// 		//cout<<"pushing "<<vecForBin<<endl;
// 		// for(unsigned int j=0;j<vecForBin->size();j++){
// 		//     cout<<"v "<<(vecForBin->at(j))<<endl;
// 		// }
// 		//re-init
// 		//vecForBin =  new vector< string  > ();		
// 		//vecForBin =  new vector< AlleleRecords  > ();
// 		//vecForBin->reserve(sizeBins);
// 		//buffer = new char [sizeBlock*gp.getSizeRecord()];
// 		datachunk * chunkToAdd      = new datachunk;
// 		chunkToAdd->buffer          = new char [sizeBins*gp.getSizeRecord()];
// 		cout<<"CREATING BUFFER3 "<<(void*)chunkToAdd->buffer<<endl;
// 		chunkToAdd->sizeRecordsRead = 0;


// 		lastBin=currentBin;
// 		//
// 	    }
// 	}else{
// 	    //cout<<"old bin"<<endl;
// 	}
// #endif	
