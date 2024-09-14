#include "IniFileParser.h"


IniFileParser::IniFileParser(const std::string& filenameAux) 
{   
    //set the filename
    filename = filenameAux;

    std::ifstream file(filename);
    if (!file) 
	{
        std::cout << "Error opening file: " << filename << std::endl;
        return;
    }

    std::string line;
    std::string currentSection;

    while (std::getline(file, line)) 
	{
        line = trim(line);
        if (line.empty() || line[0] == ';' || line[0] == '#') 
            continue;

        if (line[0] == '[') 
		{
            size_t closingBracket = line.find(']');
            if (closingBracket == std::string::npos)
			{
                std::cout << "Malformed section header: " << line << std::endl;
                continue;
            }

            currentSection = trim(line.substr(1, closingBracket - 1));
            sections[currentSection] = {};
        } 
		else 
		{
            size_t pos = line.find('=');
            if (pos == std::string::npos) 
			{
                std::cout << "Malformed line (missing '=' sign): " << line << std::endl;
                continue;
            }

            std::string key = trim(line.substr(0, pos));
            std::string value = trim(line.substr(pos + 1));
            if (!currentSection.empty()) 
			{
                sections[currentSection][key] = value;
            }
        }
    }
}

std::string IniFileParser::getValue(const std::string& section, const std::string& key) const 
{
    auto secIt = sections.find(section);
    if (secIt != sections.end()) 
	{
        auto keyIt = secIt->second.find(key);
        if (keyIt != secIt->second.end()) 
    	{
            return keyIt->second;
        }
    }

    return "";
}

std::vector<std::map<std::string, std::string>> IniFileParser::getSectionsData(const std::string& sectionPrefix) const 
{
    std::vector<std::map<std::string, std::string>> results;
    for (const auto& entry : sections) 
	{
        if (entry.first.find(sectionPrefix) == 0) 
		{
            results.push_back(entry.second);
        }
    }

    return results;
}

std::vector<std::pair<std::string, std::map<std::string, std::string>>> IniFileParser::getSections(const std::string& sectionPrefix) const 
{
    std::vector<std::pair<std::string, std::map<std::string, std::string>>> results;

    for (const auto& entry : sections) 
	{
        if (entry.first.find(sectionPrefix) == 0) 
		{
            results.emplace_back(entry.first, entry.second);  // Store section name and its data as a pair
        }
    }

    return results;
}

int IniFileParser::getInt(const std::string& section, const std::string& key) const 
{
    std::string value = getValue(section, key);
    if (value.empty()) 
    {
        return 0;
    }
    else
    {
        return std::stoi(value);
    }
}

int IniFileParser::getInt(const std::string& section, const std::string& key, int defaultValue) const 
{
    std::string value = getValue(section, key);
    if (value.empty()) 
    {
        return defaultValue;
    }
    else
    {
        return std::stoi(value);
    }
}

int IniFileParser::getInt(const std::map<std::string, std::string>& section, const std::string& key) const 
{
    auto it = section.find(key);
    if ( it != section.end() )
    {
        return std::stoi(it->second);
    }
    else
    {
        return 0;
    }   
}

int IniFileParser::getInt(const std::map<std::string, std::string>& section, const std::string& key, int defaultValue) const 
{
    auto it = section.find(key);
    if ( it != section.end() )
    {
        return std::stoi(it->second);
    }
    else
    {
        return defaultValue;
    }   
}

double IniFileParser::getDouble(const std::string& section, const std::string& key) const 
{   
    std::string value = getValue(section, key);
    if (value.empty()) 
    {
        return 0.0;
    }
    else
    {
        return std::stod(value);
    }
}

double IniFileParser::getDouble(const std::string& section, const std::string& key, double defaultValue) const 
{
    std::string value = getValue(section, key);
    if (value.empty()) 
    {
        return defaultValue;
    }
    else
    {
        return std::stod(value);
    }
}

double IniFileParser::getDouble(const std::map<std::string, std::string>& section, const std::string& key) const 
{
    auto it = section.find(key);
    if ( it != section.end() )
    {
        return std::stod(it->second);
    }
    else
    {
        return 0.0;
    }   
}

double IniFileParser::getDouble(const std::map<std::string, std::string>& section, const std::string& key, double defaultValue) const 
{
    auto it = section.find(key);
    if ( it != section.end() )
    {
        return std::stod(it->second);
    }
    else
    {
        return defaultValue;
    }   
}

std::string IniFileParser::trim(const std::string& str) 
{
    const char* whitespace = " \t\n\r\f\v";
    size_t start = str.find_first_not_of(whitespace);
    size_t end = str.find_last_not_of(whitespace);
    if (start == std::string::npos || end == std::string::npos)
	{
		return "";
	}
	else
	{
		return str.substr(start, end - start + 1);
	}
}
